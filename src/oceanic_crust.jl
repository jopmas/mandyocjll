# New oceanic crust and lithosphere at the spreading ridges (oceanic_crust = on). Every column of the mesh makes its own
# crust from the melt of its mantle, so that any number of ridges works. The particles keep the melt fraction that they
# have already given (mantle_melt): the latent heat is taken from the temperature only once, when they melt.
using Printf

"Layers that become oceanic crust: the sources and the layer of the residual mantle."
crust_sources(m) = m.oceanic_mantle_layer >= 0 ? union(m.oceanic_crust_sources, m.oceanic_mantle_layer) : m.oceanic_crust_sources

"Stops the run if the parameters do not make sense (n layers, the last one is the air)."
function check_oceanic_crust(m, layers)
    m.use_oceanic_crust || return
    air = length(layers.layer_density) - 1
    m.dimensions == 2 || error("oceanic_crust = on is only available in 2D")
    m.use_magmatism && error("use either oceanic_crust or magmatism: with both, the latent heat of the melting would be taken twice")
    0 <= m.oceanic_crust_layer < air || error("oceanic_crust_layer = $(m.oceanic_crust_layer): give a layer from 0 to $(air - 1) (the layer $air is the air)")
    isempty(m.oceanic_crust_sources) && error("oceanic_crust = on needs oceanic_crust_sources (mantle layers that melt, e.g. 0,1)")
    all(l -> 0 <= l < air, m.oceanic_crust_sources) || error("oceanic_crust_sources: the layers go from 0 to $(air - 1)")
    m.oceanic_crust_layer in crust_sources(m) && error("oceanic_crust_layer cannot be one of the layers that melt")
    -1 <= m.oceanic_mantle_layer < air || error("oceanic_mantle_layer = $(m.oceanic_mantle_layer): the layers go from 0 to $(air - 1)")
    m.oceanic_crust_max_thickness > 0 || error("oceanic_crust_max_thickness must be positive")
    m.oceanic_crust_ridge_depth > 0 || error("oceanic_crust_ridge_depth must be positive")
    return
end

"Solidus (deg C) of the fertile mantle at the depth (m) below the surface of the rock (the solidus of the magmatism)."
mantle_solidus(m, depth) = m.solidus_reference_temperature + m.solidus_pressure_gradient * m.mantle_density * m.gravity_acceleration * max(depth, 0.0)

"Fall of the temperature (K) per unit of melt fraction: the latent heat T dS divided by the heat capacity."
latent_temperature(m, T) = (T + 273) * m.melting_entropy / m.heat_capacity

"""
Increment of the melt fraction of the mantle at T (deg C) and depth (m) that has already given `melt`: the excess of the
temperature over the solidus, which rises with the depletion, pays the latent heat and the rise of the solidus.
"""
function mantle_melt_increment(m, T, depth, melt = 0.0)
    excess = T - mantle_solidus(m, depth) - m.solidus_depletion_gradient * melt
    excess > 0 || return 0.0
    return min(excess / (latent_temperature(m, T) + m.solidus_depletion_gradient), 1.0 - melt)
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

"Temperature of the whole mesh on every rank: T[i+1, k+1]."
function gather_temperature(m, da_Thermal, temperature)
    T = zeros(m.Nx, m.Nz)
    PETSc.with_local_array!(temperature; write = false) do a
        sx, sz, _, mx, mz, _ = Int.(LibPETSc.DMDAGetCorners(P, da_Thermal))
        T[sx+1:sx+mx, sz+1:sz+mz] .= reshape(a, mx, mz)
    end
    return MPI.Allreduce!(T, +, MPI.COMM_WORLD)
end

"Depth (m) of a point below the surface of the rock."
depth_of(surface_depth, i, rx, z) = -z - ((1 - rx) * surface_depth[i+1] + rx * surface_depth[i+2])

"""
Melts the mantle particles (the sources and the residual mantle) above their solidus and takes the latent heat from the
temperature of the nodes: the mean fall of the temperature of the particles around each node, with the weights of the
interpolation. `T` (gather_temperature) and the vector `temperature` are updated, except at the top and the bottom.
"""
function melt_mantle!(m, swarm, da_Thermal, temperature, T, surface_depth)
    fall, weight = zeros(m.Nx, m.Nz), zeros(m.Nx, m.Nz)
    sources = crust_sources(m)
    with_field(swarm, PIC_COORDINATES, Float64) do coor
    with_field(swarm, "layer", PInt) do layer
    with_field(swarm, MANTLE_MELT, Float64) do melt
        for p in eachindex(layer)
            (i, rx), (k, rz) = locate_x(m, coor[2p-1]), locate_z(m, coor[2p])
            rx = clamp(rx, 0, 1); rz = clamp(rz, 0, 1); dT = 0.0
            if layer[p] in sources
                Tp = linear_interpolation(rx, rz, T[i+1, k+1], T[i+2, k+1], T[i+1, k+2], T[i+2, k+2])
                dF = mantle_melt_increment(m, Tp, depth_of(surface_depth, i, rx, coor[2p]), melt[p])
                melt[p] += dF; dT = latent_temperature(m, Tp) * dF
            end
            for (ii, kk, w) in ((i + 1, k + 1, (1 - rx) * (1 - rz)), (i + 2, k + 1, rx * (1 - rz)), (i + 1, k + 2, (1 - rx) * rz), (i + 2, k + 2, rx * rz))
                fall[ii, kk] += w * dT; weight[ii, kk] += w
            end
        end
    end end end
    for a in (fall, weight)
        MPI.Allreduce!(a, +, MPI.COMM_WORLD)
        m.periodic_boundary && (a[1, :] .+= a[end, :]; a[end, :] .= a[1, :])       # full ring: the last column is the first one
    end
    any(>(0), fall) || return
    for k in 2:m.Nz-1, i in 1:m.Nx
        weight[i, k] > 0 && (T[i, k] -= fall[i, k] / weight[i, k])
    end
    PETSc.with_local_array!(temperature; write = true) do a
        sx, sz, _, mx, mz, _ = Int.(LibPETSc.DMDAGetCorners(P, da_Thermal))
        reshape(a, mx, mz) .= @view T[sx+1:sx+mx, sz+1:sz+mz]
    end
    return
end

"""
Thickness of crust (m) that the mantle of each node column makes: the integral over the depth of the melt fraction that its
particles gave. A column is a ridge if the mantle is still above the solidus shallower than oceanic_crust_ridge_depth; the
melt under a thicker plate stays below it (no crust).
"""
function melt_thickness(m, swarm, T, surface_depth, air)
    melted, number = zeros(m.Nx - 1, m.Nz - 1), zeros(Int, m.Nx - 1, m.Nz - 1)
    with_field(swarm, PIC_COORDINATES, Float64) do coor
    with_field(swarm, "layer", PInt) do layer
    with_field(swarm, MANTLE_MELT, Float64) do melt
        for p in eachindex(melt)
            i, k = locate_x(m, coor[2p-1])[1] + 1, locate_z(m, coor[2p])[1] + 1
            layer[p] == air || (melted[i, k] += melt[p]); number[i, k] += 1
        end
    end end end
    MPI.Allreduce!(melted, +, MPI.COMM_WORLD); MPI.Allreduce!(number, +, MPI.COMM_WORLD)
    h = columns_to_nodes(m, [sum(element_dz(m, k - 1) * melted[i, k] / max(number[i, k], 1) for k in 1:m.Nz-1) for i in 1:m.Nx-1])
    for i in 1:m.Nx
        ridge = any(0:m.Nz-1) do k
            depth = -node_z(m, k) - surface_depth[i]
            0 <= depth <= m.oceanic_crust_ridge_depth && T[i, k+1] > mantle_solidus(m, depth)
        end
        h[i] = ridge ? min(h[i], m.oceanic_crust_max_thickness) : 0.0
    end
    return h
end

"""
New oceanic crust of a time step: melts the mantle (melt_mantle!), then turns the particles of the source layers shallower
than the thickness of crust of their column into oceanic crust, and, with oceanic_mantle_layer, those that gave more melt
than oceanic_mantle_min_melt into residual mantle. The new crust takes the weakening_seed of its layer; the residual mantle
keeps its strain. Returns the number of particles of each kind.
"""
function make_oceanic_crust!(s)
    m, layers, swarm = s.m, s.layers, s.particle_swarm
    air = length(layers.layer_density) - 1
    surface_depth = columns_to_nodes(m, air_thickness(m, swarm, air))
    T = gather_temperature(m, s.da_Thermal, s.temperature)
    melt_mantle!(m, swarm, s.da_Thermal, s.temperature, T, surface_depth)
    thickness = melt_thickness(m, swarm, T, surface_depth, air)
    crust, residual, sources = m.oceanic_crust_layer, m.oceanic_mantle_layer, crust_sources(m)
    seed = max(layers.layer_weakening_seed[crust+1], 0.0)
    new_crust = new_mantle = 0
    with_field(swarm, PIC_COORDINATES, Float64) do coor
    with_field(swarm, "layer", PInt) do layer
    with_field(swarm, "geoq_fac", Float64) do factor
    with_field(swarm, "strain_fac", Float64) do strain
    with_field(swarm, MANTLE_MELT, Float64) do melt
        for p in eachindex(layer)
            layer[p] in sources || continue
            i, rx = locate_x(m, coor[2p-1])
            h = (1 - rx) * thickness[i+1] + rx * thickness[i+2]
            if h > 0 && depth_of(surface_depth, i, rx, coor[2p]) < h
                layer[p] = crust; factor[p] = layers.layer_viscosity_factor[crust+1]; strain[p] = seed; new_crust += 1
            elseif residual >= 0 && layer[p] != residual && melt[p] > m.oceanic_mantle_min_melt
                layer[p] = residual; factor[p] = layers.layer_viscosity_factor[residual+1]; new_mantle += 1
            end
        end
    end end end end end
    return MPI.Allreduce(new_crust, +, MPI.COMM_WORLD), MPI.Allreduce(new_mantle, +, MPI.COMM_WORLD)
end
