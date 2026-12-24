# Extraction of the melt to the surface (magmatic.cpp). The melting itself is in update_loop! (rheology.jl),
# the latent heat in assemble_rhs! (thermal.jl). Include after surface.jl.
using Printf

"Volume of melt already extracted (previous_magmatic_volume)."
mutable struct MeltExtraction
    previous_melt_volume::Float64        # previous_magmatic_volume (m2)
end
MeltExtraction() = MeltExtraction(0.0)

"""
Position of the shallowest particle that melted since the last extraction, among all ranks: (x, z), or (x, y, z) in 3D;
z = -Inf if none melted. A tie (MELT_TIE_DEPTH) is won by the smallest x (then y), also between ranks.
"""
function global_shallowest_melt(s)
    comm = MPI.COMM_WORLD; p = s.shallowest_melt
    z_high = MPI.Allreduce(p[end], max, comm)
    z_high == -Inf && return no_melt(s.m)
    tied = p[end] >= z_high - MELT_TIE_DEPTH
    x_high = MPI.Allreduce(tied ? p[1] : Inf, min, comm)
    s.m.dimensions == 3 || return (x_high, z_high)
    return (x_high, MPI.Allreduce(tied && p[1] == x_high ? p[2] : Inf, min, comm), z_high)
end

"""
Volume of melt created since the last extraction. If no particle melted, a positive volume (the volume on the mesh
changes a little when the particles move) waits for the next extraction. Returns the volume to extract (0: nothing)
and the position of the shallowest melt.
"""
function new_melt!(ex::MeltExtraction, s, total, unit, say)
    volume = total - ex.previous_melt_volume; melt = global_shallowest_melt(s)
    say(@sprintf("Volume of magmatism created: %g %s", volume, unit))
    if volume > 0 && melt[end] == -Inf
        say("No particle melted since the last extraction: nothing is extracted")
        return 0.0, melt
    end
    ex.previous_melt_volume = total
    s.shallowest_melt = no_melt(s.m)
    return max(volume, 0.0), melt
end

"""
calc_magmatic_extraction and magmatic_extrusive: the melt created since the last extraction (sum of Phi on the
mesh nodes times the element area) is added to the surface as a Gaussian (sigma = 10 km) centered on the
shallowest particle that melted since the last extraction, and the air below the new surface becomes
magmatic_layer. Returns the number of particles that changed layer.
"""
function extract_melt!(ex::MeltExtraction, s::Model, sf::Surface2D, say)
    m = s.m
    # uniform mesh: the rule of the C++ code; refined mesh: the integral of Phi (trapezoidal rule)
    total = is_annulus(m) ? melt_volume_annulus(m, s.da_Thermal, s.fields.melt_fraction_field) :
        uniform_x(m) && uniform_z(m) ? LibPETSc.VecSum(P, s.fields.melt_fraction_field) * element_size_x(m) * element_size_z(m) :
        melt_volume2(m, s.da_Thermal, s.fields.melt_fraction_field)
    volume, (x_high, z_high) = new_melt!(ex, s, total, "m2", say)
    volume > 0 || return 0
    say(@sprintf("x_magma_high: %f\nz_magma_high: %f", x_high, z_high))
    sigma = 10000.0                      # (m) fixed in the C++ code
    amplitude = volume / (sigma * sqrt(2 * 3.14159))
    dxs = sf.x[2] - sf.x[1]              # dx_sed: the first point is shifted by epsilon_x
    ring = full_annulus(m)
    for j in eachindex(sf.z)
        d = (j - 1) * dxs - x_high
        ring && (d -= m.Lx * round(d / m.Lx))         # the shortest way around the ring
        sf.z[j] += amplitude * exp(-d * d / (2 * sigma * sigma))
    end
    return update_particles_with_surface!(sf, m, s.layers, s.particle_swarm; new_layer = m.magmatic_layer)
end

"""
Volume of melt in 3D: integral of Phi on the mesh (trapezoidal rule: weight 1/2 per boundary plane). The 2D code
uses, as the C++ code, the sum of Phi on the nodes times the element area, which counts the boundary nodes fully.
"""
function melt_volume3(m, da_Thermal, Phi)
    uniform_mesh(m) || return melt_volume_refined(m, da_Thermal, Phi)
    v = 0.0
    PETSc.with_local_array!(Phi; write = false) do a
        A = owned_view3(da_Thermal, a)
        for k in axes(A, 3), j in axes(A, 2), i in axes(A, 1)
            w = (i == 0 || i == m.Nx - 1 ? 0.5 : 1.0) * (j == 0 || j == m.Ny - 1 ? 0.5 : 1.0) * (k == 0 || k == m.Nz - 1 ? 0.5 : 1.0)
            v += w * A[i, j, k]
        end
    end
    return MPI.Allreduce(v, +, MPI.COMM_WORLD) * element_size_x(m) * element_size_y(m) * element_size_z(m)
end

"""
The same in 3D (not in the C++ code): the volume is the integral of Phi (melt_volume3), and it
is added to the surface as a 2D Gaussian (sigma = 10 km, as in 2D) centered on the shallowest particle that melted
(ties won by the smallest x, then the smallest y).
"""
function extract_melt!(ex::MeltExtraction, s::Model, sf::Surface3D, say)
    m = s.m
    total = melt_volume3(m, s.da_Thermal, s.fields.melt_fraction_field)
    volume, (x_high, y_high, z_high) = new_melt!(ex, s, total, "m3", say)
    volume > 0 || return 0
    say(@sprintf("x_magma_high: %f\ny_magma_high: %f\nz_magma_high: %f", x_high, y_high, z_high))
    sigma = 10000.0
    amplitude = volume / (2 * 3.14159 * sigma * sigma)
    for j in eachindex(sf.y), i in eachindex(sf.x)
        d2 = (sf.x[i] - x_high)^2 + (sf.y[j] - y_high)^2
        sf.z[i, j] += amplitude * exp(-d2 / (2 * sigma * sigma))
    end
    return update_particles_with_surface!(sf, m, s.layers, s.particle_swarm; new_layer = m.magmatic_layer)
end

"Length of the node i along a direction (half of each element around it): the weight of the trapezoidal rule."
nodal_length(size, i, N) = ((i > 0 ? size(i - 1) : 0.0) + (i < N - 1 ? size(i) : 0.0)) / 2

"Integral of Phi on a refined mesh (trapezoidal rule), in 2D (m2) or 3D (m3)."
function melt_volume_refined(m, da_Thermal, Phi)
    lx(i) = nodal_length(e -> element_dx(m, e), i, m.Nx); lz(k) = nodal_length(e -> element_dz(m, e), k, m.Nz)
    v = 0.0
    PETSc.with_local_array!(Phi; write = false) do a
        if m.dimensions == 3
            A = owned_view3(da_Thermal, a); ly(j) = nodal_length(e -> element_dy(m, e), j, m.Ny)
            for k in axes(A, 3), j in axes(A, 2), i in axes(A, 1); v += lx(i) * ly(j) * lz(k) * A[i, j, k]; end
        else
            sx, sz, _, mx, mz, _ = Int.(LibPETSc.DMDAGetCorners(P, da_Thermal))
            A = OffsetArray(reshape(a, mx, mz), sx:sx+mx-1, sz:sz+mz-1)
            for k in axes(A, 2), i in axes(A, 1); v += lx(i) * lz(k) * A[i, k]; end
        end
    end
    return MPI.Allreduce(v, +, MPI.COMM_WORLD)
end
melt_volume2(m, da_Thermal, Phi) = melt_volume_refined(m, da_Thermal, Phi)

"""
Volume of melt in the annulus (m2 of the section): the rule of the 2D code (Phi on the nodes times the area of an
element; the trapezoidal rule in a refined mesh) with the area of each node scaled by r/R_outer, since the logical
x is the arc length at the outer radius. In the full ring the last column of nodes (the copy of the first) is left out,
and the first one takes half of the elements on both sides of the seam.
"""
function melt_volume_annulus(m, da_Thermal, Phi)
    uniform = uniform_x(m) && uniform_z(m)
    seam = m.periodic_boundary ? element_dx(m, m.Nx - 2) / 2 : 0.0        # half of the last element, for the column i = 0
    lx(i) = uniform ? element_size_x(m) : nodal_length(e -> element_dx(m, e), i, m.Nx) + (i == 0 ? seam : 0.0)
    lz(k) = uniform ? element_size_z(m) : nodal_length(e -> element_dz(m, e), k, m.Nz)
    v = 0.0
    PETSc.with_local_array!(Phi; write = false) do a
        sx, sz, _, mx, mz, _ = Int.(LibPETSc.DMDAGetCorners(P, da_Thermal))
        A = OffsetArray(reshape(a, mx, mz), sx:sx+mx-1, sz:sz+mz-1)
        for k in axes(A, 2), i in axes(A, 1)
            m.periodic_boundary && i == m.Nx - 1 && continue        # full ring: the copy of the column i = 0
            v += lx(i) * lz(k) * A[i, k] / metric_x(m, node_z(m, k))
        end
    end
    return MPI.Allreduce(v, +, MPI.COMM_WORLD)
end

