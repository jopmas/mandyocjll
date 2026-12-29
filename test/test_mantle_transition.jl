# julia --project=. test/mpirun.jl N test_mantle_transition.jl
# Exchange between the upper and the lower mantle (mantle_transition.jl): the particles of each side of the transition in 2D, in the
# full ring and in 3D, the layers that must not change, mantle that crosses the transition and comes back, and the error messages.
using Mandyocjll, MPI, Printf
const M = Mandyocjll
M.PETSc.initialize(M.P)
const comm = MPI.COMM_WORLD
failures = 0
report(ok, s) = (ok || (global failures += 1); MPI.Comm_rank(comm) == 0 && println("RESULT ", ok ? "OK   " : "FAIL ", "np=", MPI.Comm_size(comm), " ", s))
const D, Z = 1000e3, 437e3                      # depth of the model and of the transition, inside an element
const FACTORS = [1.0, 2.0, 3.0, 4.0, 5.0]
total(a) = MPI.Allreduce(a, +, comm)

# layers: 0 lower mantle, 1 upper mantle, 2 slab, 3 wedge, 4 air. The interface of the lower mantle is a wave around the
# transition, with 100 km of amplitude; the slab (2) crosses the transition in the middle of the model
function layers_of(m)
    n = 5; I = zeros(m.Nx * (m.dimensions == 3 ? m.Ny : 1), n - 1)
    for c in axes(I, 1)
        x = M.node_x(m, (c - 1) % m.Nx) / m.Lx; slab = 0.45 < x < 0.55
        I[c, :] .= slab ? (-800e3, -800e3, -100e3, -50e3) : (-Z + 100e3 * sinpi(4x), -200e3, -200e3, -50e3)
    end
    return M.LayerProperties(; layer_viscosity_factor = FACTORS, layer_density = [3300.0, 3300, 3300, 3300, 1], layer_radiogenic_heat = zeros(n),
        layer_pre_exponential_factor = ones(n), layer_power_law_exponent = ones(n), layer_activation_energy = zeros(n), layer_activation_volume = zeros(n),
        layer_cohesion_min = fill(4e6, n), layer_cohesion_max = fill(2e7, n), layer_friction_angle_min = fill(0.03, n), layer_friction_angle_max = fill(0.26, n),
        layer_weakening_seed = fill(-1.0, n), layer_thermal_conductivity = fill(1e-6, n), interface_depths = I, reactions = nothing)
end
function model(; ring = false, three = false, options...)
    m = M.ModelParameters(; Nx = 41, Nz = 41, Ny = three ? 4 : 2, Ly = 200e3, dimensions = three ? 3 : 2, Lx = ring ? 2pi * 6371e3 : 1000e3, domain_depth = D,
        periodic_boundary = ring, geometry = ring ? :annulus : :cartesian, particles_per_element_x = 3, particles_per_element_z = 4,
        use_mantle_transition = true, mantle_transition_depth = Z, mantle_transition_upper = [1, 3], options...)
    return three ? M.Model3D(m, layers_of(m); temperature = (i, j, k) -> 1000.0, velocity = (i, j, k) -> (0.0, 0.0, 0.0)) :
        M.Model(m, layers_of(m); temperature = (i, k) -> 1000.0, velocity = (i, k) -> (0.0, 0.0), location = :shim)
end
field(s, name, T) = M.with_field(copy, s.particle_swarm, name, T)
depths(s) = (d = s.m.dimensions; -field(s, M.PIC_COORDINATES, Float64)[d:d:end])
expected(l, h) = l == 0 && h < Z ? 1 : l in (1, 3) && h >= Z ? 0 : Int(l)

for (name, options) in (("box", (;)), ("full ring", (; ring = true)), ("3D", (; three = true)))
    s = model(; options...); h, l0, f0 = depths(s), field(s, "layer", M.PInt), field(s, "geoq_fac", Float64); strain0 = field(s, "strain_fac", Float64)
    up, down = total(count((l0 .== 0) .& (h .< Z))), total(count(in.(l0, Ref((1, 3))) .& (h .>= Z)))
    rose, sank = M.exchange_mantle!(s); l, f = field(s, "layer", M.PInt), field(s, "geoq_fac", Float64); changed = l .!= l0
    report(up > 0 && down > 0 && (rose, sank) == (up, down) && total(count(l .!= expected.(l0, h))) == 0, "$name: $rose particles rose and $sank sank, each one on its side of the transition")
    report(total(count(f[changed] .!= FACTORS[l[changed].+1])) == 0 && total(count(f[.!changed] .!= f0[.!changed])) == 0 && field(s, "strain_fac", Float64) == strain0,
        "$name: viscosity factor of the new layer; the strain does not change")
    slab = total(count((l0 .== 2) .& (h .>= Z)))
    report(slab > 0 && l[l0 .== 2] == l0[l0 .== 2] && l[l0 .== 4] == l0[l0 .== 4], "$name: the slab ($slab particles below the transition) and the air keep their layers")
    report(M.exchange_mantle!(s) == (0, 0), "$name: a second exchange changes nothing")
end

# mantle that goes down across the transition and comes back (moved by hand, 100 km each way); the wedge comes back as the first layer
let s = model(; mantle_transition_upper = [3, 1])
    M.exchange_mantle!(s); h, l0 = depths(s), field(s, "layer", M.PInt)
    move!(dz) = M.with_field(c -> (c[2:2:end] .+= dz; nothing), s.particle_swarm, M.PIC_COORDINATES, Float64)
    inside = (h .> Z - 100e3) .& (h .< Z) .& (l0 .!= 2); n = total(count(inside))
    move!(-100e3); a = M.exchange_mantle!(s); down = field(s, "layer", M.PInt)
    move!(+100e3); b = M.exchange_mantle!(s); back = field(s, "layer", M.PInt)
    report(n > 0 && a == (0, n) && b == (n, 0) && all(==(0), down[inside]) && all(==(3), back[inside]) && back[.!inside] == l0[.!inside],
        "$n particles sink 100 km and come back: lower mantle below the transition, the first layer of the upper mantle above it")
end

let l = layers_of(M.ModelParameters(; Nx = 5, Nz = 5, Lx = 1e6, domain_depth = D))
    stops(; o...) = try M.check_mantle_transition(M.ModelParameters(; domain_depth = D, use_mantle_transition = true, mantle_transition_upper = [1, 3], o...), l); false catch; true end
    report(!stops() && stops(mantle_transition_upper = Int[]) && stops(mantle_transition_upper = [0, 1]) && stops(mantle_transition_upper = [4]) && stops(mantle_transition_lower = 4) &&
        stops(mantle_transition_lower = -1) && stops(mantle_transition_depth = 0.0) && stops(mantle_transition_depth = D) && !stops(use_mantle_transition = false, mantle_transition_upper = Int[]), "wrong parameters stop the run")
    d = Dict("nx" => "5", "nz" => "5", "lx" => "1e5", "lz" => "1e6"); a = M.ModelParameters(d)
    b = M.ModelParameters(merge(d, Dict("mantle_transition" => "on", "mantle_transition_depth" => "720e3", "mantle_transition_upper" => "1,4", "mantle_transition_lower" => "2")))
    report(!a.use_mantle_transition && b.use_mantle_transition && b.mantle_transition_depth == 720e3 && b.mantle_transition_upper == [1, 4] && b.mantle_transition_lower == 2, "reader")
end
MPI.Comm_rank(comm) == 0 && println(failures == 0 ? "all OK" : "$failures failed")
