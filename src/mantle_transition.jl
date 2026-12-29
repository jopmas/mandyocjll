# Exchange between the upper and the lower mantle (mantle_transition = on). A layer carries its rheology wherever its
# particles go; here the mantle that crosses the depth of the transition becomes the layer of its new side.

"Stops the run if the parameters do not make sense (n layers, the last one is the air)."
function check_mantle_transition(m, layers)
    m.use_mantle_transition || return
    air = length(layers.layer_density) - 1; upper, lower = m.mantle_transition_upper, m.mantle_transition_lower
    0 <= lower < air || error("mantle_transition_lower = $lower: give a layer from 0 to $(air - 1) (the layer $air is the air)")
    isempty(upper) && error("mantle_transition = on needs mantle_transition_upper (layers of the upper mantle, e.g. 1,4)")
    all(l -> 0 <= l < air, upper) || error("mantle_transition_upper: the layers go from 0 to $(air - 1)")
    lower in upper && error("the layer $lower cannot be in the upper and in the lower mantle (mantle_transition_upper, mantle_transition_lower)")
    0 < m.mantle_transition_depth < m.domain_depth || error("mantle_transition_depth must be inside the model, in m below its top (as in interfaces.txt)")
    return
end

"""
Particles of the lower mantle above the transition become the first layer of the upper mantle, and those of the layers of the
upper mantle below it become the lower mantle. Returns how many rose and how many sank, in all the ranks.
"""
function exchange_mantle!(s)
    m, factors = s.m, s.layers.layer_viscosity_factor; d = m.dimensions
    upper, lower, z = m.mantle_transition_upper, m.mantle_transition_lower, -m.mantle_transition_depth
    rose = sank = 0
    with_field(s.particle_swarm, PIC_COORDINATES, Float64) do coor
    with_field(s.particle_swarm, "layer", PInt) do layer
    with_field(s.particle_swarm, "geoq_fac", Float64) do factor
        for p in eachindex(layer)
            above = coor[d*p] > z
            if above && layer[p] == lower
                layer[p] = first(upper); rose += 1
            elseif !above && layer[p] in upper
                layer[p] = lower; sank += 1
            else
                continue
            end
            factor[p] = factors[layer[p]+1]
        end
    end end end
    return MPI.Allreduce(rose, +, MPI.COMM_WORLD), MPI.Allreduce(sank, +, MPI.COMM_WORLD)
end
