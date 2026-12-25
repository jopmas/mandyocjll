# julia --project=. test/mpirun.jl N test_oceanic_crust.jl
# New oceanic crust and residual mantle at the ridges (oceanic_crust.jl): thickness of the crust against the integral of
# the melt fraction, particles converted, two ridges at once, the seam of the full ring, and the error messages.
using Mandyocjll, MPI, Printf
const M = Mandyocjll
M.PETSc.initialize(M.P)
const comm = MPI.COMM_WORLD
failures = 0
report(ok, s) = (ok || (global failures += 1); MPI.Comm_rank(comm) == 0 && println("RESULT ", ok ? "OK   " : "FAIL ", "np=", MPI.Comm_size(comm), " ", s))
const AIR, D, H0 = 20e3, 320e3, 5e3

# layers: 0 mantle, 1 residual mantle, 2 oceanic crust, 3 continental crust, 4 air
function layers_of(m, surface)
    n = 5; I = zeros(m.Nx, n - 1)
    for i in 0:m.Nx-1
        x = M.node_x(m, i); top = surface(x)
        continent = 0.4 < x / m.Lx < 0.6
        I[i+1, :] .= (continent ? top - 30e3 : top, continent ? top - 30e3 : top, continent ? top - 30e3 : top, top)
    end
    return M.LayerProperties(; layer_viscosity_factor = [1.0, 2.0, 3.0, 4.0, 5.0], layer_density = [3300.0, 3300, 3000, 2700, 1], layer_radiogenic_heat = zeros(n),
        layer_pre_exponential_factor = ones(n), layer_power_law_exponent = ones(n), layer_activation_energy = zeros(n), layer_activation_volume = zeros(n),
        layer_cohesion_min = fill(4e6, n), layer_cohesion_max = fill(2e7, n), layer_friction_angle_min = fill(0.03, n), layer_friction_angle_max = fill(0.26, n),
        layer_weakening_seed = [-1.0, -1, 0.7, -1, -1], layer_thermal_conductivity = fill(1e-6, n), interface_depths = I, reactions = nothing)
end

"Model with ridges (columns at `hot` deg C up to the surface) around the given x/Lx, and a cold plate (400 deg C) elsewhere."
function ridge_model(; ring = false, ridges = (0.2, 0.8), hot = 1350.0, surface = x -> -AIR, lid = 0.0, residual = -1, z_nodes = Float64[], options...)
    R = 6371e3; Lx = ring ? 2pi * R : 800e3
    m = M.ModelParameters(; Nx = 81, Nz = 65, Lx, domain_depth = D, periodic_boundary = ring, geometry = ring ? :annulus : :cartesian, outer_radius = R,
        particles_per_element_x = 5, particles_per_element_z = 8, use_oceanic_crust = true, oceanic_crust_layer = 2, oceanic_crust_sources = [0],
        oceanic_mantle_layer = residual, z_nodes, options...)
    distance(x) = minimum(abs(x / Lx - r - round(x / Lx - r) * ring) for r in ridges)
    temperature(i, k) = M.node_z(m, k) > -AIR + 1 ? 0.0 : distance(M.node_x(m, i)) < 0.0501 && M.node_z(m, k) < 1 - AIR - lid ? hot : 400.0
    return M.Model(m, layers_of(m, surface); temperature, velocity = (i, k) -> (0.0, 0.0), location = :shim), distance
end
particles(s) = M.with_field(c -> copy(c), s.particle_swarm, M.PIC_COORDINATES, Float64), M.with_field(copy, s.particle_swarm, "layer", M.PInt)

"Integral over the depth of the melt fraction of a mantle at the constant temperature T."
function exact_thickness(m, T)
    g = m.solidus_pressure_gradient * m.mantle_density * m.gravity_acceleration
    return (T - m.solidus_reference_temperature)^2 / (2g * ((T + 273) * m.melting_entropy / m.heat_capacity + m.solidus_depletion_gradient))
end

# 1. thickness of the crust of each column, in a uniform and in a refined mesh
for (name, z_nodes) in (("uniform", Float64[]), ("refined", vcat(collect(range(-D, -120e3, 33)), collect(range(-120e3, 0, 33))[2:end])))
    s, distance = ridge_model(; z_nodes)
    h = M.melt_thickness(s.m, s.da_Thermal, s.temperature, fill(AIR, s.m.Nx)); e = exact_thickness(s.m, 1350.0)
    under = [distance(M.node_x(s.m, i)) < 0.0501 for i in 0:s.m.Nx-1]
    report(maximum(abs.(h[under] .- e)) < 0.002e && all(h[.!under] .== 0), @sprintf("thickness, %s mesh: %.0f m, exact %.0f m; 0 under the cold plate", name, maximum(h), e))
end

# under a cold lid the mantle keeps the melt that it had when it entered the lid; no crust under a thick one
for lid in (10e3, 40e3)
    s, _ = ridge_model(; lid); h = maximum(M.melt_thickness(s.m, s.da_Thermal, s.temperature, fill(AIR, s.m.Nx)))
    F(z) = M.mantle_melt_fraction(s.m, 1350.0, z); g = (F(0) - F(lid)) / lid
    e = lid <= s.m.oceanic_crust_ridge_depth ? exact_thickness(s.m, 1350.0) - g * lid^2 / 2 : 0.0
    report(abs(h - e) <= 0.002e, @sprintf("cold lid of %.0f km: %.0f m of crust, exact %.0f m", lid / 1e3, h, e))
end

# 2. particles: exactly the mantle shallower than the crust of its column, at the two ridges; the continent stays
for (name, ring, ridges) in (("box, two ridges", false, (0.2, 0.8)), ("full ring, ridges at the seam and in the continent", true, (0.0, 0.5)))
    s, distance = ridge_model(; ring, ridges); m = s.m
    before = particles(s)[2]; made = M.make_oceanic_crust!(s)[1]; coor, after = particles(s)
    air = M.columns_to_nodes(m, M.air_thickness(m, s.particle_swarm, 4)); h = M.melt_thickness(m, s.da_Thermal, s.temperature, air)
    wrong = 0; count_at = zeros(Int, length(ridges))
    for p in eachindex(after)
        i, rx = M.locate_x(m, coor[2p-1]); hp = (1 - rx) * h[i+1] + rx * h[i+2]
        expected = before[p] == 0 && -coor[2p] - AIR < hp ? 2 : before[p]
        abs(-coor[2p] - AIR - hp) > 1e-3 && (wrong += after[p] != expected)
        if after[p] == 2
            q = argmin([abs(coor[2p-1] / m.Lx - r - round(coor[2p-1] / m.Lx - r) * ring) for r in ridges]); count_at[q] += 1
        end
    end
    wrong = MPI.Allreduce(wrong, +, comm); count_at = MPI.Allreduce(count_at, +, comm)
    ok = wrong == 0 && sum(count_at) == made && (ring ? count_at[1] > 0 && count_at[2] == 0 : count_at[1] > 0 && 0.9 < count_at[1] / count_at[2] < 1.1)
    report(ok, "$name: $made particles of new crust ($(join(count_at, " and "))), $wrong wrong")
    seed = M.with_field(st -> all(p -> after[p] != 2 || st[p] == 0.7, eachindex(after)), s.particle_swarm, "strain_fac", Float64) &&
        M.with_field(f -> all(p -> after[p] != 2 || f[p] == 3.0, eachindex(after)), s.particle_swarm, "geoq_fac", Float64)
    report(MPI.Allreduce(seed, &, comm), "$name: strain and viscosity factor of the layer of crust")
    report(M.make_oceanic_crust!(s) == (0, 0), "$name: nothing more to make with the same temperature")
end

# 3. residual mantle: the mantle that melted more than the limit, below the crust
let (s, distance) = ridge_model(; residual = 1)
    m = s.m; crust, mantle = M.make_oceanic_crust!(s); coor, layer = particles(s)
    g = m.solidus_pressure_gradient * m.mantle_density * m.gravity_acceleration
    base = (1350.0 - m.solidus_reference_temperature - 0.05 * ((1350.0 + 273) * m.melting_entropy / m.heat_capacity + m.solidus_depletion_gradient)) / g
    inside = [layer[p] == 1 for p in eachindex(layer) if distance(coor[2p-1]) < 0.0374 && layer[p] != 2 && layer[p] != 4 && -coor[2p] - AIR < base]
    below = [layer[p] == 0 for p in eachindex(layer) if -coor[2p] - AIR > base + 1]
    report(MPI.Allreduce(all(inside) && all(below), &, comm) && mantle > 0, @sprintf("residual mantle down to %.1f km: %d particles", base / 1e3, mantle))
    # a residual mantle that reaches the surface still becomes crust
    M.with_field(l -> (l[l .== 2] .= 1; nothing), s.particle_swarm, "layer", M.PInt)
    report(M.make_oceanic_crust!(s)[1] == crust, "the residual mantle that rises also becomes crust")
end

# 4. surface with relief (no surface tracking): the crust follows it; grains of rock in the air do not move it
let relief = x -> -AIR + 3e3 * sinpi(4x / 800e3)
    s, _ = ridge_model(; surface = relief); m = s.m
    coor, layer = particles(s)
    M.with_field(l -> (for p in eachindex(l); l[p] == 4 && p % 200 == 0 && (l[p] = 3); end; nothing), s.particle_swarm, "layer", M.PInt)
    d = M.air_thickness(m, s.particle_swarm, 4)
    e = maximum(abs(d[i+1] + (relief(M.node_x(m, i)) + relief(M.node_x(m, i + 1))) / 2) for i in 0:m.Nx-2)
    report(e < M.element_dz(m, 0) / 5, @sprintf("height of the surface with relief: error %.0f m, elements of %.0f m", e, M.element_dz(m, 0)))
end

# 5. limits and messages
let (s, _) = ridge_model(; oceanic_crust_max_thickness = 4e3)
    report(maximum(M.melt_thickness(s.m, s.da_Thermal, s.temperature, fill(AIR, s.m.Nx))) == 4e3, "oceanic_crust_max_thickness")
    l = s.layers; stops(; o...) = try M.check_oceanic_crust(M.ModelParameters(; use_oceanic_crust = true, oceanic_crust_layer = 2, oceanic_crust_sources = [0], o...), l); false catch; true end
    report(!stops() && stops(oceanic_crust_layer = -1) && stops(oceanic_crust_layer = 4) && stops(oceanic_crust_sources = Int[]) && stops(oceanic_crust_sources = [0, 2]) &&
        stops(oceanic_crust_sources = [4]) && stops(oceanic_mantle_layer = 2) && stops(oceanic_mantle_layer = 4) && stops(dimensions = 3), "wrong parameters stop the run")
    d = Dict("nx" => "5", "nz" => "5", "lx" => "1e5", "lz" => "1e5", "oceanic_crust" => "on", "oceanic_crust_layer" => "3", "oceanic_crust_sources" => "0,1", "oceanic_mantle_layer" => "2")
    m = M.ModelParameters(d); report(m.use_oceanic_crust && m.oceanic_crust_layer == 3 && m.oceanic_crust_sources == [0, 1] && m.oceanic_mantle_layer == 2, "reader")
end
MPI.Comm_rank(comm) == 0 && println(failures == 0 ? "all OK" : "$failures failed")
