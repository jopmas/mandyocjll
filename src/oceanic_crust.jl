# New oceanic crust and lithosphere at the spreading ridges (oceanic_crust = on; not in the C++ code). Unlike the
# magmatism (magmatism.jl), it has no state: every column of the mesh makes its own crust from its temperature, so
# that any number of ridges works, and nothing depends on the time step or on the nonlinear iterations.
using Printf

"Layers that become oceanic crust: the sources and the layer of the residual mantle."
crust_sources(m) = m.oceanic_mantle_layer >= 0 ? union(m.oceanic_crust_sources, m.oceanic_mantle_layer) : m.oceanic_crust_sources

"Stops the run if the parameters do not make sense (n layers, the last one is the air)."
function check_oceanic_crust(m, layers)
    m.use_oceanic_crust || return
    air = length(layers.layer_density) - 1
    m.dimensions == 2 || error("oceanic_crust = on is only available in 2D")
    0 <= m.oceanic_crust_layer < air || error("oceanic_crust_layer = $(m.oceanic_crust_layer): give a layer from 0 to $(air - 1) (the layer $air is the air)")
    isempty(m.oceanic_crust_sources) && error("oceanic_crust = on needs oceanic_crust_sources (mantle layers that melt, e.g. 0,1)")
    all(l -> 0 <= l < air, m.oceanic_crust_sources) || error("oceanic_crust_sources: the layers go from 0 to $(air - 1)")
    m.oceanic_crust_layer in crust_sources(m) && error("oceanic_crust_layer cannot be one of the layers that melt")
    -1 <= m.oceanic_mantle_layer < air || error("oceanic_mantle_layer = $(m.oceanic_mantle_layer): the layers go from 0 to $(air - 1)")
    m.oceanic_crust_max_thickness > 0 || error("oceanic_crust_max_thickness must be positive")
    m.oceanic_crust_ridge_depth > 0 || error("oceanic_crust_ridge_depth must be positive")
    return
end

"""
Melt fraction of the fertile mantle at T (deg C) and depth (m) below the surface of the rock, with the solidus of the
magmatism: the excess of temperature over the solidus pays the latent heat and the rise of the solidus with the depletion.
"""
function mantle_melt_fraction(m, T, depth)
    pressure = m.mantle_density * m.gravity_acceleration * max(depth, 0.0)
    excess = T - m.solidus_reference_temperature - m.solidus_pressure_gradient * pressure
    excess > 0 || return 0.0
    return min(excess / ((T + 273) * m.melting_entropy / m.heat_capacity + m.solidus_depletion_gradient), 1.0)
end

"""
Thickness of the air (m) in each column of elements, from the fraction of air particles of its elements: the grains of
rock in the air (or of air in the rock) weigh only their volume. The surface of the rock is at z = -thickness.
"""
function air_thickness(m, swarm, air)
    count_air = Dict{Tuple{Int, Int}, Tuple{Int, Int}}()
    with_field(swarm, PIC_COORDINATES, Float64) do coor
        with_field(swarm, "layer", PInt) do layer
            for p in eachindex(layer)
                key = (locate_x(m, coor[2p-1])[1], locate_z(m, coor[2p])[1])
                a, n = get(count_air, key, (0, 0)); count_air[key] = (a + (layer[p] == air), n + 1)
            end
        end
    end
    thickness = zeros(m.Nx - 1)
    for i in 0:m.Nx-2, k in 0:m.Nz-2                               # in this order: the rounding does not depend on the Dict
        a, n = get(count_air, (i, k), (0, 0))
        a > 0 && (thickness[i+1] += element_dz(m, k) * a / n)
    end
    return MPI.Allreduce(thickness, +, MPI.COMM_WORLD)
end

"Values of the columns of elements at the nodes: the mean of the two neighbors (across the seam if periodic)."
function columns_to_nodes(m, v)
    left(i) = i > 1 ? v[i-1] : m.periodic_boundary ? v[end] : v[1]
    right(i) = i < m.Nx ? v[i] : m.periodic_boundary ? v[1] : v[end]
    return [(left(i) + right(i)) / 2 for i in 1:m.Nx]
end

"""
Thickness of crust (m) that the mantle under each node column makes: the integral over the depth of the melt fraction that
the mantle reached while it rose. Under a ridge the mantle comes from below, so this is the largest melt fraction from the
base of the column up to that depth: the mantle that has cooled near the surface already gave its melt. A column is a ridge if
the mantle still melts shallower than oceanic_crust_ridge_depth; the melt under a thicker plate stays below it (no crust).
"""
function melt_thickness(m, da_Thermal, temperature, surface_depth)
    T = zeros(m.Nx, m.Nz)                                          # all the columns, complete on every rank
    PETSc.with_local_array!(temperature; write = false) do a
        sx, sz, _, mx, mz, _ = Int.(LibPETSc.DMDAGetCorners(P, da_Thermal))
        T[sx+1:sx+mx, sz+1:sz+mz] .= reshape(a, mx, mz)
    end
    MPI.Allreduce!(T, +, MPI.COMM_WORLD)
    h = zeros(m.Nx)
    for i in 1:m.Nx
        largest, shallowest = 0.0, Inf
        for k in 0:m.Nz-1                                          # from the base to the surface
            depth = -node_z(m, k) - surface_depth[i]
            depth < 0 && break
            F = mantle_melt_fraction(m, T[i, k+1], depth)
            F > 0 && (shallowest = depth)
            largest = max(largest, F)
            above = k < m.Nz - 1 ? element_dz(m, k) : 0.0          # trapezoidal rule; the shallowest node of rock goes up to the surface
            dz = (k > 0 ? element_dz(m, k - 1) / 2 : 0.0) + (depth < above ? depth : above / 2)
            h[i] += dz * largest
        end
        h[i] = shallowest <= m.oceanic_crust_ridge_depth ? min(h[i], m.oceanic_crust_max_thickness) : 0.0
    end
    return h
end

"""
Turns the particles of the source layers shallower than the thickness of crust of their column into oceanic crust, and,
with oceanic_mantle_layer, those that melt more than oceanic_mantle_min_melt into residual mantle. The new crust takes
the weakening_seed of its layer; the residual mantle keeps its strain. Returns the number of particles of each kind.
"""
function make_oceanic_crust!(s)
    m, layers = s.m, s.layers
    air = length(layers.layer_density) - 1
    surface_depth = columns_to_nodes(m, air_thickness(m, s.particle_swarm, air))
    thickness = melt_thickness(m, s.da_Thermal, s.temperature, surface_depth)
    residual = m.oceanic_mantle_layer
    maximum(thickness) > 0 || return 0, 0
    crust, sources = m.oceanic_crust_layer, crust_sources(m)
    seed = max(layers.layer_weakening_seed[crust+1], 0.0)
    global_to_local(s.da_Thermal, s.temperature, s.local_temperature)
    new_crust = new_mantle = 0
    PETSc.with_local_array!(s.local_temperature; write = false) do t
        T = local_view(s.da_Thermal, t)
        with_field(s.particle_swarm, PIC_COORDINATES, Float64) do coor
        with_field(s.particle_swarm, "layer", PInt) do layer
        with_field(s.particle_swarm, "geoq_fac", Float64) do factor
        with_field(s.particle_swarm, "strain_fac", Float64) do strain
            for p in eachindex(layer)
                layer[p] in sources || continue
                x, z = coor[2p-1], coor[2p]
                i, rx = locate_x(m, x)
                h = (1 - rx) * thickness[i+1] + rx * thickness[i+2]
                h > 0 || continue
                depth = -z - ((1 - rx) * surface_depth[i+1] + rx * surface_depth[i+2])
                if depth < h
                    layer[p] = crust; factor[p] = layers.layer_viscosity_factor[crust+1]; strain[p] = seed; new_crust += 1
                elseif residual >= 0 && layer[p] != residual
                    k, rz = locate_z(m, z)
                    q = m.periodic_boundary ? (i < firstindex(T, 1) ? i + m.Nx : i + 1 > lastindex(T, 1) ? i - m.Nx : i) : i
                    Tp = linear_interpolation(rx, rz, T[q, k], T[q+1, k], T[q, k+1], T[q+1, k+1])
                    if mantle_melt_fraction(m, Tp, depth) > m.oceanic_mantle_min_melt
                        layer[p] = residual; factor[p] = layers.layer_viscosity_factor[residual+1]; new_mantle += 1
                    end
                end
            end
        end end end end
    end
    return MPI.Allreduce(new_crust, +, MPI.COMM_WORLD), MPI.Allreduce(new_mantle, +, MPI.COMM_WORLD)
end
