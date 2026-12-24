# 3D particles and coupled model (DMSwarm_3d.cpp, moveSwarm, Swarm2Mesh_3d, Swarm_add_remove_3d, calc_pressure_3d,
# shift_pressure_3d). Include after rheology.jl. As in 2D, the elements also have the diffusivity of their layer
# (the C++ code does not compute geoq_kappa in 3D) and the shear heating.

trilinear_weights(rx, ry, rz) = ((1 - rx) * (1 - ry) * (1 - rz), rx * (1 - ry) * (1 - rz), (1 - rx) * ry * (1 - rz), rx * ry * (1 - rz),
    (1 - rx) * (1 - ry) * rz, rx * (1 - ry) * rz, (1 - rx) * ry * rz, rx * ry * rz)

"Element (i, j, k) and position inside it, after keeping the point inside the domain (moveSwarm in 3D)."
function locate3(m, x, y, z)
    e = m.boundary_offset
    x = clamp(x, e, m.Lx - e); y = clamp(y, e, m.Ly - e); z = clamp(z, e - m.domain_depth, -e)
    (i, rx), (j, ry), (k, rz) = locate_x(m, x), locate_y(m, y), locate_z(m, z)
    return i, j, k, rx, ry, rz, z
end

# ---- swarm (createSwarm_3d) -------------------------------------------------------------
function create_particle_swarm3d(m::ModelParameters, da_Veloc; init)
    si, sj, sk, milocal, mjlocal, mklocal = Int.(LibPETSc.DMDAGetCorners(P, da_Veloc))
    CELL_CONTEXT[] = CellContext(da_Veloc.ptr, si, sk, milocal, mklocal, m, sj, mjlocal)
    cell_dm = LibPETSc.DMShellCreate(P, MPI.COMM_WORLD)
    LibPETSc.DMSetDimension(P, cell_dm, PInt(3))
    shim = Libdl.dlsym(Libdl.dlopen(SHIM_LIBRARY), :mandyoc_set_cell_dm_ops)
    loc = @cfunction(locate_points, Cint, (Ptr{Cvoid}, Ptr{Cvoid}, Cint, Ptr{Cvoid}))
    nei = @cfunction(get_neighbors, Cint, (Ptr{Cvoid}, Ptr{PInt}, Ptr{Ptr{Cint}}))
    @ccall $shim(cell_dm.ptr::Ptr{Cvoid}, loc::Ptr{Cvoid}, nei::Ptr{Cvoid})::Cint
    swarm = LibPETSc.DMCreate(P, MPI.COMM_WORLD)
    LibPETSc.DMSetType(P, swarm, "swarm")
    LibPETSc.DMSetDimension(P, swarm, PInt(3))
    LibPETSc.DMSwarmSetType(P, swarm, LibPETSc.DMSWARM_PIC)
    LibPETSc.DMSwarmSetCellDM(P, swarm, cell_dm)
    for (name, type) in SWARM_FIELDS
        LibPETSc.DMSwarmRegisterPetscDatatypeField(P, swarm, name, PInt(1), type)
    end
    for name in melt_field_names(m)
        LibPETSc.DMSwarmRegisterPetscDatatypeField(P, swarm, name, PInt(1), LibPETSc.PETSC_DOUBLE)
    end
    LibPETSc.DMSwarmFinalizeFieldRegister(P, swarm)
    nx, ny, nz = m.particles_per_element_x, m.particles_per_element_y, m.particles_per_element_z
    ppe = particles_per_element(m)
    xs, ys, zs = si:min(si + milocal, m.Nx - 1)-1, sj:min(sj + mjlocal, m.Ny - 1)-1, sk:min(sk + mklocal, m.Nz - 1)-1
    cells = [(i, j, k) for k in zs for j in ys for i in xs]
    LibPETSc.DMSwarmSetLocalSizes(P, swarm, PInt(length(cells) * ppe), PInt(4))
    with_field(swarm, PIC_COORDINATES, Float64) do coor
    with_field(swarm, "itag", PInt) do itag
    with_field(swarm, "layer", PInt) do layer
    with_field(swarm, "geoq_fac", Float64) do viscosity_factor
    with_field(swarm, "strain_fac", Float64) do strain
        p = 0
        for (i, j, k) in cells, cx in 0:nx-1, cy in 0:ny-1, cz in 0:nz-1
            p += 1
            id = ((k * (m.Ny - 1) + j) * (m.Nx - 1) + i) * ppe + (cx * ny + cy) * nz + cz + 1
            r(c) = unit_random(m.random_seed, id, c) * m.particles_perturb_factor
            dx, dy, dz = element_dx(m, i), element_dy(m, j), element_dz(m, k)
            x0 = uniform_x(m) ? i * dx : node_x(m, i); y0 = uniform_y(m) ? j * dy : node_y(m, j)
            z0 = uniform_z(m) ? -m.domain_depth + k * dz : node_z(m, k)
            x = x0 + (0.5 + cx + r(1)) * dx / nx; y = y0 + (0.5 + cy + r(2)) * dy / ny
            z = z0 + (0.5 + cz + r(3)) * dz / nz
            coor[3p-2] = x; coor[3p-1] = y; coor[3p] = z
            itag[p] = id; strain[p] = 0.0
            layer[p], viscosity_factor[p] = init(x, y, z, id)
        end
    end end end end end
    for (name, value) in zip(melt_field_names(m), (1.0, 0.0, 0.0))
        with_field(a -> (a .= value; nothing), swarm, name, Float64)
    end
    LibPETSc.DMSwarmMigrate(P, swarm, LibPETSc.PETSC_TRUE)
    return swarm, cell_dm
end

# ---- RK4 in 3D -----------------------------------------------------------------------------
"""
Velocity at (x, y, z), kept inside the domain as the particles (locate3); V from local_view3 of da_advection. With
periodic_boundary, x is wrapped and the element is read from its periodic image when the rank has it only as a
ghost (as interpolate_velocity in 2D).
"""
function interpolate_velocity3(m, V, x, y, z)
    m.periodic_boundary && (x = mod(x, m.Lx))
    i, j, k, rx, ry, rz, _ = locate3(m, x, y, z)
    if m.periodic_boundary
        i < firstindex(V, 2) && (i += m.Nx)
        i + 1 > lastindex(V, 2) && (i -= m.Nx)
    end
    w8 = trilinear_weights(rx, ry, rz); nodes = element_nodes3(i, j, k)
    return ntuple(c -> sum(w8[q] * V[c, nodes[q]...] for q in 1:8), 3)
end

"Velocity at the time t_n + f*dt of the step: linear between V0 (t_n, Veloc) and V1 (t_n+1, Veloc_fut)."
function velocity_in_time3(m, V0, V1, x, y, z, f)
    a = interpolate_velocity3(m, V0, x, y, z)
    V1 === V0 && return a
    b = interpolate_velocity3(m, V1, x, y, z)
    return (1 - f) .* a .+ f .* b
end

"""
Mean velocity of the step by the fourth-order Runge-Kutta in 3D (x_n+1 = x_n + dt*v), with the velocity varying
linearly in time from V0 (t_n) to V1 (t_n+1). A stage outside the domain is stopped at the boundary (locate3); V0 and
V1 need the ghosts of da_advection (stencil 2) for the stages in the neighbor element. With periodic_boundary, the
stages are wrapped in x (interpolate_velocity3).
"""
function runge_kutta_4_velocity3(m, V0, V1, x, y, z, dt)
    A = velocity_in_time3(m, V0, V1, x, y, z, 0.0)
    B = velocity_in_time3(m, V0, V1, x + A[1] * dt / 2, y + A[2] * dt / 2, z + A[3] * dt / 2, 0.5)
    C = velocity_in_time3(m, V0, V1, x + B[1] * dt / 2, y + B[2] * dt / 2, z + B[3] * dt / 2, 0.5)
    D = velocity_in_time3(m, V0, V1, x + C[1] * dt, y + C[2] * dt, z + C[3] * dt, 1.0)
    return (A .+ 2 .* B .+ 2 .* C .+ D) ./ 6
end

# ---- threads ------------------------------------------------------------------------------
"f(p) for each p in `range`: with the Julia threads if `threaded` (f must then write only to the entries of p)."
function foreach_particle(f, threaded, range)
    if threaded && Threads.nthreads() > 1
        Threads.@threads for ch in collect(Iterators.partition(range, cld(length(range), 8Threads.nthreads())))
            for p in ch; f(p); end
        end
    else
        for p in range; f(p); end
    end
    return nothing
end

# ---- moveSwarm in 3D: T, P, strain, viscosity, melt and (Euler or RK4) position -------
"Shallower melting particle in 3D: as `shallower` in 2D, ties won by the smallest x, then the smallest y."
shallower3(x, y, z, x0, y0, z0) = z > z0 + MELT_TIE_DEPTH || (z >= z0 - MELT_TIE_DEPTH && (x < x0 || (x == x0 && y < y0)))

"""
As update_particles! in 2D: Euler with `local_velocity`, or RK4 with `runge_kutta_4 = (V0, V1)`, the local velocities
at the start and at the end of the step; all from `da_advection`. `shallowest` and the value returned are (x, y, z).
"""
function update_particles3!(m, range, layers, swarm, da_advection, local_velocity, da_Thermal, local_temperature,
    local_pressure_thermal_mesh, dt; move = false, runge_kutta_4 = nothing, shallowest = no_melt(m))
    e_b = m.boundary_offset
    shallowest = Ref(shallowest)                                    # x_magma_high, y, z_magma_high
    extra = runge_kutta_4 === nothing ? () : runge_kutta_4
    PETSc.with_local_array!(local_velocity, local_temperature, local_pressure_thermal_mesh, extra...; write = false) do v, t, pr, rk...
        V, T, Pn = local_view3(da_advection, v, 3), local_view3(da_Thermal, t), local_view3(da_Thermal, pr)
        stages = isempty(rk) ? nothing : map(a -> local_view3(da_advection, a, 3), rk)
        with_field(swarm, PIC_COORDINATES, Float64) do coor
        with_field(swarm, "layer", PInt) do layer
        with_field(swarm, "geoq_fac", Float64) do viscosity
        with_field(swarm, "strain_fac", Float64) do strain
        with_field(swarm, "strain_rate_fac", Float64) do strain_rate
        with_melt_fields(m, swarm) do melt
            # without magmatism each particle is independent: Julia threads (`julia -t N`); with it, `shallowest` is
            # a reduction over the particles in order, so the loop stays serial
            foreach_particle(melt === nothing, eachindex(layer)) do p
                i, j, k, rx, ry, rz, z = locate3(m, coor[3p-2], coor[3p-1], coor[3p])
                dx, dy, dz = element_dx(m, i), element_dy(m, j), element_dz(m, k)
                w8 = trilinear_weights(rx, ry, rz); nodes = element_nodes3(i, j, k)
                Tp = sum(w8[n] * T[nodes[n]...] for n in 1:8); Pp = sum(w8[n] * Pn[nodes[n]...] for n in 1:8)
                kx, ky, kz = 2rx - 1, 2ry - 1, 2rz - 1
                e1 = e2_ = e3 = e4 = e5 = e6 = 0.0                  # strain[0..5]
                n = 0
                for ez in (-1, 1), ey in (-1, 1), ex in (-1, 1)
                    n += 1
                    Nx = ex * (1 + ey * ky) * (1 + ez * kz) / 4 / dx
                    Ny = (1 + ex * kx) * ey * (1 + ez * kz) / 4 / dy
                    Nz = (1 + ex * kx) * (1 + ey * ky) * ez / 4 / dz
                    u, vv, w = V[1, nodes[n]...], V[2, nodes[n]...], V[3, nodes[n]...]
                    e1 += Nx * u; e2_ += Ny * vv; e3 += Nz * w
                    e4 += Ny * u + Nx * vv; e5 += Nz * vv + Ny * w; e6 += Nx * w + Nz * u
                end
                mean = (e1 + e2_ + e3) / 3
                e2 = sqrt(((e1 - mean)^2 + (e2_ - mean)^2 + (e3 - mean)^2 + (e4^2 + e5^2 + e6^2) / 2) / 2)
                if move && stages === nothing
                    xn = coor[3p-2] + dt * sum(w8[q] * V[1, nodes[q]...] for q in 1:8)
                    coor[3p-2] = m.periodic_boundary ? mod(xn, m.Lx) : xn
                    coor[3p-1] += dt * sum(w8[q] * V[2, nodes[q]...] for q in 1:8)
                    coor[3p] += dt * sum(w8[q] * V[3, nodes[q]...] for q in 1:8)
                elseif move        # RK4 from the position at t_n (inside the domain); T, P and strain rate stay there
                    x0 = clamp(coor[3p-2], e_b, m.Lx - e_b); y0 = clamp(coor[3p-1], e_b, m.Ly - e_b)
                    u = runge_kutta_4_velocity3(m, stages..., x0, y0, z, dt)
                    xn = coor[3p-2] + dt * u[1]
                    coor[3p-2] = m.periodic_boundary ? mod(xn, m.Lx) : xn; coor[3p-1] += dt * u[2]; coor[3p] += dt * u[3]
                end
                strain[p] += dt * e2
                strain_rate[p] = e2
                if m.use_strain_healing
                    s = strain[p] - dt * m.strain_healing_rate * exp(-m.strain_healing_activation_factor *
                        (m.strain_healing_reference_temperature + 273) / (Tp + 273))
                    strain[p] = max(s, 0.0)
                end
                viscosity[p] = particle_viscosity(m, range, layers, layer[p] + 1, Tp, Pp, z, e2, strain[p])
                if melt !== nothing                 # as in 2D, at the position before the move (kept inside)
                    dphi = melt_particle!(m, melt, p, Tp, Pp)
                    xc = uniform_x(m) ? (i + rx) * dx : node_x(m, i) + rx * dx
                    yc = uniform_y(m) ? (j + ry) * dy : node_y(m, j) + ry * dy
                    dphi > 0 && shallower3(xc, yc, z, shallowest[]...) && (shallowest[] = (xc, yc, z))
                    viscosity[p] *= melt_viscosity_factor(melt[2][p])
                end
            end
        end end end end end end
    end
    move && LibPETSc.DMSwarmMigrate(P, swarm, LibPETSc.PETSC_TRUE)
    return shallowest[]
end

# ---- Swarm2Mesh_3d ----------------------------------------------------------------------
"Vectors and per-thread sums of particles_to_mesh3!, made once (with -dm_vec_type cuda a new vector costs a cudaMalloc)."
struct ScatterBuffers3
    L::NTuple{11, Any}                   # rho, H, strain rate, weight | viscosity, kappa, count | strain | X, Phi, dPhi
    g::Any; d::Any                       # global vectors of the quotients
    sums::Vector{NTuple{11, Vector{Float64}}}  # [thread][array]
end
const SCATTER_BUFFERS3 = Dict{Ptr{Cvoid}, ScatterBuffers3}()

function scatter_buffers3(da_Thermal)
    get!(SCATTER_BUFFERS3, da_Thermal.ptr) do
        L = ntuple(_ -> LibPETSc.DMCreateLocalVector(P, da_Thermal), 11)
        n = Int(LibPETSc.VecGetLocalSize(P, L[1]))
        nt = min(Threads.nthreads(), 16)
        ScatterBuffers3(L, LibPETSc.DMCreateGlobalVector(P, da_Thermal), LibPETSc.DMCreateGlobalVector(P, da_Thermal),
            nt == 1 ? NTuple{11, Vector{Float64}}[] : [ntuple(_ -> zeros(n), 11) for _ in 1:nt])
    end
end

"a = sum of the copies bs, with the Julia threads over the entries."
function sum_copies!(a, bs::Vector{Vector{Float64}})
    Threads.@threads for ch in collect(Iterators.partition(eachindex(a), cld(length(a), 4Threads.nthreads())))
        for n in ch
            s = 0.0
            for b in bs; s += b[n]; end
            a[n] = s
        end
    end
end

# External sums of particles_to_mesh3! (e.g. the Metal GPU of metal_experimento): fills the 11 local vectors L and
# returns true, or returns false to fall back to the Julia threads.
const PARTICLE_MESH_HOOK = Ref{Any}(nothing)

function particles_to_mesh3!(m, layers, swarm, da_Thermal, f::MeshFields)
    B = scatter_buffers3(da_Thermal); L = B.L
    harmonic = m.use_viscosity_harmonic_mean
    PARTICLE_MESH_HOOK[] !== nothing && PARTICLE_MESH_HOOK[](m, layers, swarm, da_Thermal, L) ||
    PETSc.with_local_array!(L...) do arrays...
        with_field(swarm, PIC_COORDINATES, Float64) do coor
        with_field(swarm, "layer", PInt) do layer
        with_field(swarm, "geoq_fac", Float64) do visc
        with_field(swarm, "strain_rate_fac", Float64) do rate
        with_field(swarm, "strain_fac", Float64) do strain
        with_melt_fields(m, swarm) do melt
            # Julia threads: each one sums its particles in its own copy of the 11 arrays, added at the end
            nt = max(length(B.sums), 1)
            ranges = collect(Iterators.partition(eachindex(layer), max(cld(length(layer), nt), 1)))
            sums = nt == 1 ? [arrays] : B.sums
            nt == 1 && foreach(a -> fill!(a, 0.0), arrays)
            Threads.@threads for c in eachindex(ranges)
                nt > 1 && foreach(a -> fill!(a, 0.0), sums[c])
                scatter_particles3!(m, layers, da_Thermal, sums[c], ranges[c], coor, layer, visc, rate, strain, melt, harmonic)
            end
            if nt > 1                    # the arrays get the sum of the copies, in parallel over the entries
                for q in 1:11
                    sum_copies!(arrays[q], [sums[c][q] for c in eachindex(ranges)])
                end
            end
        end end end end end end
    end
    g, d = B.g, B.d
    for (num, den, out, inv) in ((L[1], L[4], f.density_field, false), (L[2], L[4], f.radiogenic_heat_field, false),
        (L[3], L[4], f.strain_rate_field, false), (L[8], L[4], f.strain_field, false), (L[5], L[7], f.viscosity_factor, harmonic),
        (L[6], L[7], f.thermal_diffusivity_field, harmonic),
        (m.use_magmatism ? ((L[9], L[4], f.depletion_field, false), (L[10], L[4], f.melt_fraction_field, false), (L[11], L[4], f.melt_increment_field, false)) : ())...)
        for (a, b) in ((num, g), (den, d))
            LibPETSc.VecZeroEntries(P, b); LibPETSc.DMLocalToGlobal(P, da_Thermal, a, LibPETSc.ADD_VALUES, b)
        end
        element_field = out === f.viscosity_factor || out === f.thermal_diffusivity_field
        m.periodic_boundary && !element_field && (sum_periodic3!(m, da_Thermal, g); sum_periodic3!(m, da_Thermal, d))
        PETSc.with_local_array!(out, g, d) do o, a, b
            for n in eachindex(o)        # no particles: keep the previous value
                b[n] > 0 && (o[n] = inv ? b[n] / a[n] : a[n] / b[n])
            end
        end
    end
end

"Sums of the particles in `range` on the nodes and elements of `arrays` (the 11 local arrays of particles_to_mesh3!)."
function scatter_particles3!(m, layers, da_Thermal, arrays, range, coor, layer, visc, rate, strain, melt, harmonic)
    R, H, S, W, Vi, Ka, N, E, XD, PH, DP = map(a -> local_view3(da_Thermal, a), arrays)
    for p in range
        i, j, k, rx, ry, rz, _ = locate3(m, coor[3p-2], coor[3p-1], coor[3p])
        n = layer[p] + 1
        h = layers.layer_radiogenic_heat[n]
        m.use_shear_heating && (h += m.shear_heating_scale_factor * 4visc[p] * rate[p]^2 / layers.layer_density[n])
        for (w, node) in zip(trilinear_weights(rx, ry, rz), element_nodes3(i, j, k))
            R[node...] += w * layers.layer_density[n]; H[node...] += w * h; S[node...] += w * rate[p]
            E[node...] += w * strain[p]; W[node...] += w
            melt === nothing || (XD[node...] += w * melt[1][p]; PH[node...] += w * melt[2][p]; DP[node...] += w * melt[3][p])
        end
        kap = layers.layer_thermal_conductivity[n]
        Vi[i, j, k] += harmonic ? 1 / visc[p] : visc[p]; Ka[i, j, k] += harmonic ? 1 / kap : kap; N[i, j, k] += 1
    end
end

"""
periodic_boundary in 3D, as sum_periodic! in 2D: nodes 0 and Nx-1 are the same point, so both get the sum of the
two (the image of each, Nx and -1, is a ghost of the periodic mesh). Element fields are not added.
"""
function sum_periodic3!(m, da, g)
    l = LibPETSc.DMCreateLocalVector(P, da)
    global_to_local(da, g, l)
    sx, sy, sz, mx, my, mz = Int.(LibPETSc.DMDAGetCorners(P, da))
    PETSc.with_local_array!(g, l; write = (true, false)) do ga, la
        G = owned_view3(da, ga); A = local_view3(da, la)
        for k in sz:sz+mz-1, j in sy:sy+my-1
            sx == 0 && (G[0, j, k] = A[0, j, k] + A[-1, j, k])
            sx + mx == m.Nx && (G[m.Nx-1, j, k] = A[m.Nx-1, j, k] + A[m.Nx, j, k])
        end
    end
    LibPETSc.VecDestroy(P, l)
end

"""
Air in 3D: zero temperature where the density is low, and the viscous layer (sticky_blanket_air) in the elements
whose mean density is between 5 and 2160 kg/m3, as in 2D (the 3D C++ code uses the sums of the particles before
they are divided by the weights, bug 30).
"""
function air_corrections3!(m, da_Thermal, f::MeshFields, temperature)
    PETSc.with_local_array!(temperature, f.density_field; write = (true, false)) do T, rho
        for n in eachindex(T); rho[n] < m.air_threshold_density && (T[n] = 0.0); end
    end
    m.sticky_blanket_air || return
    l = LibPETSc.DMCreateLocalVector(P, da_Thermal)
    global_to_local(da_Thermal, f.density_field, l)
    xs, ys, zs = element_ranges3(m, da_Thermal)
    PETSc.with_local_array!(f.viscosity_factor, l; write = (true, false)) do va, ra
        V = owned_view3(da_Thermal, va); R = local_view3(da_Thermal, ra)
        for k in zs, j in ys, i in xs
            mean = sum(R[n...] for n in element_nodes3(i, j, k)) / 8
            5.0 < mean < 2700.0 * 0.8 && (V[i, j, k] = max(V[i, j, k], 50m.min_viscosity))
        end
    end
    LibPETSc.VecDestroy(P, l)
end

# ---- pressure -----------------------------------------------------------------------------
"Element pressure -> nodes (mean of the elements around), with zero mean pressure at the top (shift_pressure_3d)."
function pressure_to_nodes3!(m, da_Veloc, da_Thermal, pressure, local_pressure, pressure_thermal_mesh)
    global_to_local(da_Veloc, pressure, local_pressure)
    top = 0.0; count = 0
    PETSc.with_local_array!(pressure_thermal_mesh, local_pressure; write = (true, false)) do a, pl
        N = owned_view3(da_Thermal, a); E = local_view3(da_Veloc, pl, 3)
        for k in axes(N, 3), j in axes(N, 2), i in axes(N, 1)
            s = 0.0; c = 0
            for kk in (k, k - 1), jj in (j, j - 1), ii in (i, i - 1)
                0 <= ii < m.Nx - 1 && 0 <= jj < m.Ny - 1 && 0 <= kk < m.Nz - 1 && (s += E[1, ii, jj, kk]; c += 1)
            end
            if m.periodic_boundary && (i == 0 || i == m.Nx - 1)   # the element across the seam, as in 2D
                ii = i == 0 ? -2 : m.Nx
                for kk in (k, k - 1), jj in (j, j - 1)
                    0 <= jj < m.Ny - 1 && 0 <= kk < m.Nz - 1 && (s += E[1, ii, jj, kk]; c += 1)
                end
            end
            N[i, j, k] = s / c
            k == m.Nz - 1 && !(m.periodic_boundary && i == m.Nx - 1) && (top += N[i, j, k]; count += 1)
        end
    end
    mean = MPI.Allreduce(top, +, MPI.COMM_WORLD) / MPI.Allreduce(count, +, MPI.COMM_WORLD)
    PETSc.with_local_array!(a -> a .-= mean, pressure_thermal_mesh)
end

"Initial lithostatic pressure of each element, from the interfaces at its 4 corners in x and y (calc_pressure_3d)."
function lithostatic_pressure3!(m, layers, da_Veloc, pressure)
    d = layers.interface_depths; n = size(d, 2); rho, g = layers.layer_density, m.gravity_acceleration
    node(i, j) = i + j * m.Nx + 1
    fill_field3!(pressure, da_Veloc, function (i, j, k)
        (i >= m.Nx - 1 || j >= m.Ny - 1 || k >= m.Nz - 1) && return (0.0, 0.0, 0.0)
        z = -(m.Nz - 1 - k) * m.domain_depth / (m.Nz - 1)
        I(q) = (d[node(i, j), q] + d[node(i + 1, j), q] + d[node(i, j + 1), q] + d[node(i + 1, j + 1), q]) / 4
        z > I(n) && return (rho[n+1] * g * -z, 0.0, 0.0)
        p = rho[n+1] * g * -I(n)
        for q in n:-1:2
            z > I(q - 1) && return (p + rho[q] * g * (I(q) - z), 0.0, 0.0)
            p += rho[q] * g * (I(q) - I(q - 1))
        end
        (p + rho[1] * g * (I(1) - z), 0.0, 0.0)
    end, 3)
end

# ---- Swarm_add_remove_3d -----------------------------------------------------------------
function candidate_points3(m, step, i, j, k)
    dx, dy, dz = element_dx(m, i), element_dy(m, j), element_dz(m, k)
    x0 = uniform_x(m) ? i * dx : node_x(m, i); y0 = uniform_y(m) ? j * dy : node_y(m, j)
    z0 = uniform_z(m) ? k * dz - m.domain_depth : node_z(m, k)
    id = UInt64((k * (m.Ny - 1) + j) * (m.Nx - 1) + i)
    u(c) = 2 * (unit_random(UInt64(step), id, c) + 0.5) - 1
    return [(x0 + (0.5u(3q) + 0.5) * dx, y0 + (0.5u(3q + 1) + 0.5) * dy, z0 + (0.5u(3q + 2) + 0.5) * dz)
        for q in 1:10]
end

"""
One pass: at most one particle added or removed per element, as in 2D. The choice of the removed particle and of
the candidates does not depend on the number of ranks (the C++ code uses one random sequence per rank).
"""
function add_remove_particles3!(m, swarm, step)
    coor = with_field(copy, swarm, PIC_COORDINATES, Float64)
    n = length(coor) ÷ 3
    # particles by element (counting sort on the element number, z slowest: the order of the cells (k, j, i));
    # only the elements with too many or too few particles sort theirs by position
    cellid = zeros(Int, n)
    foreach_particle(true, 1:n) do p
        i, j, k = locate3(m, coor[3p-2], coor[3p-1], coor[3p])
        cellid[p] = (k * (m.Ny - 1) + j) * (m.Nx - 1) + i
    end
    lo, hi = n == 0 ? (0, -1) : extrema(cellid)
    first_of = zeros(Int, hi - lo + 2)                              # members of cell c: order[first_of[c]:first_of[c+1]-1]
    for c in cellid; first_of[c-lo+2] += 1; end
    first_of[1] = 1; cumsum!(first_of, first_of)
    order, next = zeros(Int, n), first_of[1:end-1]
    for p in 1:n; c = cellid[p] - lo + 1; order[next[c]] = p; next[c] += 1; end
    ppe = particles_per_element(m)
    max_particles, min_particles = ppe + ppe ÷ 10 + 2, ppe - ppe ÷ 10 - 2
    d2(p, x, y, z) = (coor[3p-2] - x)^2 + (coor[3p-1] - y)^2 + (coor[3p] - z)^2
    to_remove, new_coords, sources = Int[], NTuple{3, Float64}[], Int[]
    nx1, ny1 = m.Nx - 1, m.Ny - 1
    for c in 1:hi-lo+1
        count = first_of[c+1] - first_of[c]
        (count == 0 || min_particles <= count <= max_particles) && continue
        members = sort!(order[first_of[c]:first_of[c+1]-1]; by = p -> (coor[3p-2], coor[3p-1], coor[3p]))
        id = c - 1 + lo; cell = (id % nx1, (id ÷ nx1) % ny1, id ÷ (nx1 * ny1))
        if count > max_particles
            best, chosen = 1.0e40, 0
            for p in members
                d = minimum(d2(q, coor[3p-2], coor[3p-1], coor[3p]) for q in members if q != p)
                d < best && ((best, chosen) = (d, p))
            end
            push!(to_remove, chosen); count -= 1
        end
        if count < min_particles
            best, chosen, source = 0.0, (0.0, 0.0, 0.0), 0
            for (x, y, z) in candidate_points3(m, step, cell...)
                d, closest = findmin(p -> d2(p, x, y, z), members)
                d > best && ((best, chosen, source) = (d, (x, y, z), members[closest]))
            end
            push!(new_coords, chosen); push!(sources, source)
        end
    end
    properties = [(name, T, with_field(a -> a[sources], swarm, name, T)) for (name, T) in
        (("layer", PInt), ("geoq_fac", Float64), ("strain_fac", Float64), ("strain_rate_fac", Float64),
        ((name, Float64) for name in melt_field_names(m))...)]
    for p in sort(to_remove; rev = true)
        LibPETSc.DMSwarmRemovePointAtIndex(P, swarm, PInt(p - 1))
    end
    if !isempty(new_coords)
        old = Int(LibPETSc.DMSwarmGetLocalSize(P, swarm))
        LibPETSc.DMSwarmAddNPoints(P, swarm, PInt(length(new_coords)))
        with_field(swarm, PIC_COORDINATES, Float64) do a
            for (q, (x, y, z)) in enumerate(new_coords); a[3(old+q)-2] = x; a[3(old+q)-1] = y; a[3(old+q)] = z; end
        end
        for (name, T, values) in properties
            with_field(a -> (a[old+1:old+length(values)] = values; nothing), swarm, name, T)
        end
        with_field(a -> (a[old+1:end] .= 0; nothing), swarm, "itag", PInt)
    end
    return Tuple(MPI.Allreduce([length(new_coords), length(to_remove)], +, MPI.COMM_WORLD))
end

# ---- model ------------------------------------------------------------------------------------
function Model3D(m, layers; temperature, velocity, velocity_mask = nothing, initial_strain = (x, y, z, layer) -> 0.0)
    dv, dT = create_velocity_mesh3d(m), create_thermal_mesh3d(m); da = create_advection_mesh3d(m, dv)
    n = size(layers.interface_depths, 2)
    function layer_at(x, y, z, id)
        (i, rx), (j, ry) = locate_x(m, x), locate_y(m, y)
        d = layers.interface_depths; node(a, b) = a + b * m.Nx + 1
        for q in 1:n
            h = d[node(i, j), q] * (1 - rx) * (1 - ry) + d[node(i + 1, j), q] * rx * (1 - ry) +
                d[node(i, j + 1), q] * (1 - rx) * ry + d[node(i + 1, j + 1), q] * rx * ry
            z < h && return (q - 1, layers.layer_viscosity_factor[q])
        end
        return (n, layers.layer_viscosity_factor[n+1])
    end
    swarm, cell = create_particle_swarm3d(m, dv; init = layer_at)
    with_field(swarm, "strain_fac", Float64) do s
        with_field(swarm, "layer", PInt) do l
        with_field(swarm, PIC_COORDINATES, Float64) do c
            for p in eachindex(s)
                seed = layers.layer_weakening_seed[l[p]+1]
                s[p] = seed >= 0 ? seed : initial_strain(c[3p-2], c[3p-1], c[3p], Int(l[p]))
            end
        end end
    end
    zero_vec(d) = (v = LibPETSc.DMCreateGlobalVector(P, d); LibPETSc.VecZeroEntries(P, v); v)
    T = fill_field3!(zero_vec(dT), dT, temperature); V = fill_field3!(zero_vec(dv), dv, velocity, 3); Vn = zero_vec(dv)
    m.winkler_foundation && zero_basal_vertical_velocity!(m, dv, V)  # WINKLER: the base is not prescribed
    LibPETSc.VecCopy(P, V, Vn)
    pr = zero_vec(dv); pn = zero_vec(dT)
    stokes = StokesSolver3D(m, dv, dT, V; mask = velocity_mask)
    if n > 0
        lithostatic_pressure3!(m, layers, dv, pr)
        pressure_to_nodes3!(m, dv, dT, pr, stokes.local_pressure, pn)
    end
    # advection mesh with stencil 2 (RK4 stages), as in 2D; the local velocities of the advection and of RK4 use it
    return Model(m, layers, ViscosityRange(m), dv, dT, da, swarm, cell, MeshFields(dT), T, V, Vn, zero_vec(dv), pr, pn,
        LibPETSc.DMCreateLocalVector(P, da), LibPETSc.DMCreateLocalVector(P, da), LibPETSc.DMCreateLocalVector(P, da),
        LibPETSc.DMCreateLocalVector(P, dT), LibPETSc.DMCreateLocalVector(P, dT),
        stokes, ThermalSolver3D(m, dT, dv, T), false, 0.0, 0.0, 0, no_melt(m))
end

"Time step in 3D: 10% of the time to cross the element along the component of the largest velocity (Calc_dt_calor)."
function time_step3(s::Model)
    c = zeros(3)
    PETSc.with_local_array!(s.velocity_next; write = false) do a
        for q in 1:3; c[q] = maximum(abs, @view a[q:3:end]; init = 0.0); end
    end
    c = MPI.Allreduce(c, max, MPI.COMM_WORLD)
    q = argmax(c); h = (min_element_dx(s.m), min_element_dy(s.m), min_element_dz(s.m))[q]   # refined: the smallest
    return min(0.1h / (c[q] * s.m.time_step_subdivision), s.m.max_time_step * SECONDS_PER_YEAR)
end
