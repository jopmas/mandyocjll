# julia --project=. test/mpirun.jl N test_oceanic_crust.jl
# New oceanic crust and residual mantle at the ridges (oceanic_crust.jl): thickness of the crust against the integral of
# the melt fraction, latent heat of the melting, particles converted, two ridges at once, the seam of the full ring, and the error messages.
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

surface_of(s) = M.columns_to_nodes(s.m, M.air_thickness(s.m, s.particle_swarm, 4))
"Thickness of crust of each node column with the present melt of the particles, and the temperature of the mesh."
function thickness_of(s)
    T = M.gather_temperature(s.m, s.da_Thermal, s.temperature)
    return M.melt_thickness(s.m, s.particle_swarm, T, surface_of(s), 4), T
end
change_temperature!(f, s) = (T = M.gather_temperature(s.m, s.da_Thermal, s.temperature); M.fill_field!(s.temperature, s.da_Thermal, (i, k) -> f(T[i+1, k+1], i, k), 1))

# 1. thickness of the crust of each column, in a uniform and in a refined mesh
for (name, z_nodes) in (("uniform", Float64[]), ("refined", vcat(collect(range(-D, -120e3, 35)), collect(range(-120e3, 0, 31))[2:end])))
    s, distance = ridge_model(; z_nodes); M.make_oceanic_crust!(s)
    h, T = thickness_of(s); e = exact_thickness(s.m, 1350.0); m = s.m
    under = [distance(M.node_x(m, i)) < 0.0374 for i in 0:m.Nx-1]; far = [distance(M.node_x(m, i)) > 0.0626 for i in 0:m.Nx-1]
    error = maximum(abs.(h[under] .- e))
    report(error < 0.01e && all(h[far] .== 0), @sprintf("thickness, %s mesh: exact %.0f m, error up to %.0f m; 0 under the cold plate", name, e, error))
    # latent heat: the mantle that melted is left at the solidus of its depletion, Ts + dTdX F = T0 - L F
    worst = 0.0
    for k in 1:m.Nz-1, i in 0:m.Nx-1
        depth = -M.node_z(m, k) - AIR
        (under[i+1] && depth > 0.1) || continue
        F = M.mantle_melt_increment(m, 1350.0, depth)
        worst = max(worst, abs(T[i+1, k+1] - 1350 + M.latent_temperature(m, 1350.0) * F))
    end
    report(worst < 2, @sprintf("temperature after the melting, %s mesh: error up to %.2f K, for a fall of %.0f K at the surface", name, worst,
        M.latent_temperature(m, 1350.0) * M.mantle_melt_increment(m, 1350.0, 0.0)))
end

# the heat that leaves the mesh is the latent heat of the melt of the particles
let (s, _) = ridge_model(); m = s.m
    T0 = M.gather_temperature(m, s.da_Thermal, s.temperature); M.make_oceanic_crust!(s); T1 = M.gather_temperature(m, s.da_Thermal, s.temperature)
    lost = sum((T0 .- T1) .* [(i in (1, m.Nx) ? 0.5 : 1.0) for i in 1:m.Nx, k in 1:m.Nz]) * M.element_dx(m, 0) * M.element_dz(m, 0)
    coor = particles(s)[1]; latent = 0.0
    M.with_field(s.particle_swarm, M.MANTLE_MELT, Float64) do melt
        for p in eachindex(melt)
            (i, rx), (k, rz) = M.locate_x(m, coor[2p-1]), M.locate_z(m, coor[2p])
            Tp = M.linear_interpolation(rx, rz, T0[i+1, k+1], T0[i+2, k+1], T0[i+1, k+2], T0[i+2, k+2])
            latent += M.latent_temperature(m, Tp) * melt[p]
        end
    end
    latent = MPI.Allreduce(latent, +, comm) * M.element_dx(m, 0) * M.element_dz(m, 0) / 40
    report(abs(lost / latent - 1) < 0.01, @sprintf("heat balance: %.5g K m2 leave the mesh, the particles took %.5g", lost, latent))
end

# melting while the mantle warms up: the result does not depend on the number of steps
"Melt fraction at the depth when the temperature rises from below the solidus, without melting, up to T (fine integration)."
function gradual_melt(m, T, depth)
    F, n = 0.0, 20000; Ts = M.mantle_solidus(m, depth); g = m.solidus_depletion_gradient; T > Ts || return 0.0
    for _ in 1:n; F += (T - Ts) / n / (M.latent_temperature(m, Ts + g * F) + g); end
    return F
end
for steps in (1, 10, 50)
    s, _ = ridge_model(; hot = 1000.0, ridges = (0.1, 0.3, 0.5, 0.7, 0.9)); m = s.m
    M.fill_field!(s.temperature, s.da_Thermal, (i, k) -> M.node_z(m, k) > -AIR + 1 ? 0.0 : 1000.0, 1)
    for _ in 1:steps
        change_temperature!((T, i, k) -> M.node_z(m, k) > -AIR + 1 ? 0.0 : T + 350 / steps, s); M.make_oceanic_crust!(s)
    end
    F0 = gradual_melt(m, 1350.0, 0.0); T = thickness_of(s)[2]; k = findfirst(k -> M.node_z(m, k) > -AIR - 20e3 - 1, 0:m.Nz-1); column = 10       # 20 km below the surface, under a ridge
    F = gradual_melt(m, 1350.0, 20e3); e = M.mantle_solidus(m, 20e3) + m.solidus_depletion_gradient * F
    report(abs(T[column, k] - e) < 5, @sprintf("mantle that warms up 350 K in %d steps: %.1f deg C at 20 km, exact %.1f (350 K without the latent heat: 1350)", steps, T[column, k], e))
end

# the mantle that cools keeps the melt that it gave; no crust under a thick plate
for lid in (10e3, 40e3)
    s, distance = ridge_model(); inside = [distance(M.node_x(s.m, i)) < 0.0251 for i in 0:s.m.Nx-1]     # away from the edges of the ridge (see below)
    M.make_oceanic_crust!(s); before = maximum(thickness_of(s)[1][inside])
    change_temperature!((T, i, k) -> M.node_z(s.m, k) > 1 - AIR - lid ? 300.0 : T, s); M.make_oceanic_crust!(s); h = maximum(thickness_of(s)[1][inside])
    report(abs(h - (lid < 30e3 ? before : 0.0)) < 0.005before, @sprintf("after a cold lid of %.0f km: %.0f m of crust (before %.0f m)", lid / 1e3, h, before))
end

# 2. particles: exactly the mantle shallower than the crust of its column, at the two ridges; the continent stays
for (name, ring, ridges) in (("box, two ridges", false, (0.2, 0.8)), ("full ring, ridges at the seam and in the continent", true, (0.0, 0.5)))
    s, distance = ridge_model(; ring, ridges); m = s.m
    before = particles(s)[2]; made = M.make_oceanic_crust!(s)[1]; coor, after = particles(s)
    air = surface_of(s); h = thickness_of(s)[1]
    wrong = 0; count_at = zeros(Int, length(ridges))
    for p in eachindex(after)
        i, rx = M.locate_x(m, coor[2p-1]); hp = (1 - rx) * h[i+1] + rx * h[i+2]
        expected = before[p] == 0 && hp > 0 && M.depth_of(air, i, rx, coor[2p]) < hp ? 2 : before[p]
        abs(M.depth_of(air, i, rx, coor[2p]) - hp) > 1e-3 && (wrong += after[p] != expected)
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
    # the nodes at the edges of the ridge (950 K hotter than the next ones) share the latent heat with the cold particles
    # around them, and need more than one step to reach the solidus; inside the ridge nothing changes
    inner(l) = MPI.Allreduce(count(p -> l[p] == 2 && minimum(abs(coor[2p-1] / m.Lx - r - round(coor[2p-1] / m.Lx - r) * ring) for r in ridges) < 0.025, eachindex(l)), +, comm)
    M.make_oceanic_crust!(s); a, b = inner(after), inner(particles(s)[2])
    report(0 < a <= b <= 1.005a, "$name: $(b - a) new particles inside the ridges ($a) in a second step with the same temperature")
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
    report(1 <= M.make_oceanic_crust!(s)[1] / crust < 1.05, "the residual mantle that rises also becomes crust")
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
    M.make_oceanic_crust!(s); report(maximum(thickness_of(s)[1]) == 4e3, "oceanic_crust_max_thickness")
    l = s.layers; stops(; o...) = try M.check_oceanic_crust(M.ModelParameters(; use_oceanic_crust = true, oceanic_crust_layer = 2, oceanic_crust_sources = [0], o...), l); false catch; true end
    report(!stops() && stops(oceanic_crust_layer = -1) && stops(oceanic_crust_layer = 4) && stops(oceanic_crust_sources = Int[]) && stops(oceanic_crust_sources = [0, 2]) &&
        stops(oceanic_crust_sources = [4]) && stops(oceanic_mantle_layer = 2) && stops(oceanic_mantle_layer = 4) && stops(dimensions = 3) && stops(use_magmatism = true), "wrong parameters stop the run")
    d = Dict("nx" => "5", "nz" => "5", "lx" => "1e5", "lz" => "1e5", "oceanic_crust" => "on", "oceanic_crust_layer" => "3", "oceanic_crust_sources" => "0,1", "oceanic_mantle_layer" => "2")
    m = M.ModelParameters(d); report(m.use_oceanic_crust && m.oceanic_crust_layer == 3 && m.oceanic_crust_sources == [0, 1] && m.oceanic_mantle_layer == 2, "reader")
end
MPI.Comm_rank(comm) == 0 && println(failures == 0 ? "all OK" : "$failures failed")
