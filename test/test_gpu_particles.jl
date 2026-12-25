# julia -t N --project=. test/test_gpu_particles.jl [library [part of the name of the cases]]
# Particle loops on the GPU (csrc/particles.cu) against those of Julia: the same swarm and the same fields go through both. Without a
# GPU, `library` is the stand-in of test/mock (julia --project=. test/mock/build.jl particles library.so).
# as bin/mandyocjll: the GC of Julia with threads uses SIGSEGV, which the UCX of MPI must not catch
get!(ENV, "UCX_ERROR_SIGNALS", "SIGILL,SIGBUS,SIGFPE")
for f in ("particle_swarm", "thermal", "thermal3d", "stokes", "stokes3d", "rheology", "rheology3d", "particle_control"); include("../src/$f.jl"); end
using Printf
# with magmatism, the viscosity factor of the melt is in single precision, as in the C++ code, and its last digit depends on the exp
tolerance(m) = m.use_magmatism ? 1e-8 : 1e-10

function layer_properties(; reactions = nothing)
    LayerProperties(; layer_viscosity_factor = [1.0, 3.0, 0.5, 1.0], layer_density = [3378.0, 3354.0, 2800.0, 1.0], layer_radiogenic_heat = [0.0, 9e-12, 2.5e-10, 0.0],
        layer_pre_exponential_factor = [1.393e-14, 2.4168e-15, 8.574e-28, 1e-18], layer_power_law_exponent = [3.0, 3.5, 4.0, 1.0],
        layer_activation_energy = [429e3, 540e3, 222e3, 0.0], layer_activation_volume = [15e-6, 25e-6, 0.0, 0.0], layer_weakening_seed = fill(-1.0, 4),
        layer_thermal_conductivity = [1e-6, 1.1e-6, 0.9e-6, 1e-6], reactions)
end
wave(a, b, c) = sin(3a + 0.3) * cos(2b - 0.2) * cos(c)

"State of the particles after two updates, a move and the sums on the mesh."
function run_particles(m, layers; rk4)
    D = m.dimensions; three = D == 3
    dv, dT = three ? (create_velocity_mesh3d(m), create_thermal_mesh3d(m)) : (create_velocity_mesh(m), create_thermal_mesh(m))
    da = three ? create_advection_mesh3d(m, dv) : create_advection_mesh(m, dv)
    layer_at(z) = z < -120e3 ? 0 : z < -40e3 ? 1 : z < -20e3 ? 2 : 3
    swarm, cell = three ? create_particle_swarm3d(m, dv; init = (x, y, z, id) -> (layer_at(z), 1.0)) :
        create_particle_swarm(m, dv; location = :shim, init = (x, z, id) -> (layer_at(z), 1.0))
    with_field(s -> (for p in eachindex(s); s[p] = 1.2 * (unit_random(3, p, 1) + 0.5); end), swarm, "strain_fac", Float64)
    function local_field(d, dof, f)                  # f(component, i, j, k), the same in the periodic images
        g = LibPETSc.DMCreateGlobalVector(P, d)
        three ? fill_field3!(g, d, (i, j, k) -> dof == 1 ? f(1, i, j, k) : ntuple(c -> f(c, i, j, k), dof), dof) :
            fill_field!(g, d, (i, k) -> dof == 1 ? f(1, i, 0, k) : (f(1, i, 0, k), f(3, i, 0, k)), dof)
        l = LibPETSc.DMCreateLocalVector(P, d); global_to_local(d, g, l); l
    end
    X(i) = 2pi * i / (m.Nx - 1); Y(j) = j / max(m.Ny - 1, 1); Z(k) = k / (m.Nz - 1)
    speed = 3e-9
    velocity(s) = (c, i, j, k) -> speed * s * wave(sin(X(i)) + c, Y(j) + 0.1c, Z(k) * c)
    V, V0, V1 = (local_field(da, D, velocity(s)) for s in (1.0, 0.7, 1.4))
    T = local_field(dT, 1, (c, i, j, k) -> 1500 * (1 - Z(k)) + 80 * wave(sin(X(i)), Y(j), Z(k)))
    pressure = local_field(dT, 1, (c, i, j, k) -> 3300 * 10 * m.domain_depth * (1 - Z(k)) * (1 + 0.05wave(cos(X(i)), Y(j), 0)))
    range = ViscosityRange(3m.min_viscosity, m.max_viscosity / 3); shallowest = no_melt(m)
    fields = MeshFields(dT); counts = Int[]
    update!(dt; k...) = (three ? update_particles3! : update_particles!)(m, range, layers, swarm, da, V, dT, T, pressure, dt; shallowest, k...)
    to_mesh!() = three ? particles_to_mesh3!(m, layers, swarm, dT, fields) : particles_to_mesh!(m, layers, swarm, dT, fields, T, pressure)
    shallowest = update!(0.0); to_mesh!()
    dt = 0.3min(m.Lx / (m.Nx - 1), m.domain_depth / (m.Nz - 1)) / speed
    for step in 1:3                                  # particles leave, are added and removed
        shallowest = update!(dt; move = true, (rk4 ? (; runge_kutta_4 = (V0, V1)) : (;))...)
        push!(counts, (three ? add_remove_particles3!(m, swarm, step) : add_remove_particles!(m, swarm, dv, step; location = :shim))...)
        shallowest = update!(0.0); to_mesh!()
    end
    names = ("geoq_fac", "strain_fac", "strain_rate_fac", melt_field_names(m)...)
    coor = with_field(copy, swarm, PIC_COORDINATES, Float64; write = false)
    order = sortperm(eachindex(coor)[1:D:end]; by = q -> Tuple(round.(coor[q:q+D-1]; digits = 3)))
    data = Dict{String, Vector{Float64}}("coordinates" => vec(reshape(coor, D, :)[:, order]))
    for n in names; data[n] = with_field(copy, swarm, n, Float64)[order]; end
    data["layer"] = with_field(copy, swarm, "layer", PInt)[order]
    for n in fieldnames(MeshFields); PETSc.with_local_array!(a -> (data[string(n)] = copy(a)), getfield(fields, n)); end
    return data, shallowest, counts
end

const FAILED = Ref(false)
function compare(name, m, layers = layer_properties(); rk4 = false)
    length(ARGS) < 2 || occursin(ARGS[2], name) || return
    PARTICLES_ON_GPU[] = false; GPU_PARTICLES[] = nothing
    a, sa, ca = run_particles(m, layers; rk4)
    obstacle = gpu_particles_obstacle(m); PARTICLES_ON_GPU[] = obstacle === nothing
    b, sb, cb = run_particles(m, layers; rk4)
    used = GPU_PARTICLES[] isa GpuParticles; used && free!(GPU_PARTICLES[]); GPU_PARTICLES[] = nothing
    error_of(x, y) = length(x) != length(y) ? Inf : isempty(x) || x == y ? 0.0 : maximum(abs.(x .- y)) / maximum(abs, x)
    each(k, v) = startswith(k, "geoq") || startswith(k, "visc") ? log.(v .+ (v .== 0)) : v           # the viscosity of each particle
    worst, field = findmax(k -> error_of(each(k, a[k]), each(k, b[k])), Dict(k => k for k in keys(a)))
    m.use_magmatism && !isfinite(sa[end]) && error("nothing melted")
    same = all(isfinite, a["geoq_fac"]) && ca == cb && (sa == sb || all(abs.(sa .- sb) .<= 1e-6))
    worst = MPI.Allreduce(worst, max, MPI.COMM_WORLD); same = MPI.Allreduce(Int(same && used), min, MPI.COMM_WORLD) == 1
    ok = same && worst < tolerance(m); FAILED[] |= !ok
    MPI.Comm_rank(MPI.COMM_WORLD) == 0 && @printf("RESULT %s np=%d %s: %d particles, +%d -%d, largest relative difference %.1e (%s)%s%s%s\n",
        ok ? "OK   " : "FAIL ", MPI.Comm_size(MPI.COMM_WORLD), name, length(a["layer"]), sum(ca[1:2:end]), sum(ca[2:2:end]), worst, field,
        m.use_magmatism ? @sprintf(", shallowest melt at %.1f km", sa[end] / 1e3) : "", layers.reactions === nothing ? "" : @sprintf(", density of the nodes from %.0f to %.0f", extrema(a["density_field"])...), used ? "" : ": not on the GPU ($obstacle)")
end

function main()
    isempty(ARGS) || (GPU_LIBRARY[] = abspath(ARGS[1]))
    PETSc.initialize(P); use_host_arrays!()
    base = (; Nx = 41, Nz = 21, Lx = 800e3, domain_depth = 300e3, particles_per_element_x = 5, particles_per_element_z = 5, rheology_model = 9,
        use_nonlinear_method = true, min_viscosity = 1e18, max_viscosity = 1e25)
    model(; k...) = ModelParameters(; base..., k...)
    three(; k...) = model(; dimensions = 3, Nx = 17, Ny = 7, Nz = 13, Ly = 200e3, particles_per_element_x = 3, particles_per_element_y = 3, particles_per_element_z = 3, k...)
    stretch(n, L) = (s = range(0, 1, length = n); collect(L .* (0.6s .+ 0.4s .^ 2)))
    ring = (; geometry = :annulus, outer_radius = 1000e3, periodic_boundary = true, Lx = 2pi * 1000e3)
    table = DensityTable(300.0, 50.0, 0.0, 5e8, [40sin(0.2i) + 25k for i in 1:25, k in 1:20])
    reactions = MetamorphicReactions(; layer_table = [nothing, table, nothing, nothing], layer_eclogite_density = [3378.0, 3354.0, 3400.0, 1.0],
        eclogite_pressure = 0.9e9, eclogite_temperature = 1200.0)
    melting = (; use_magmatism = true, solidus_reference_temperature = 900.0, solidus_pressure_gradient = 1e-8)
    refined = (; x_nodes = stretch(41, 800e3), z_nodes = stretch(21, 300e3) .- 300e3)
    refined.z_nodes[end] = 0.0
    compare("2D, Euler", model())
    compare("2D, RK4", model(); rk4 = true)
    for r in (0:8..., 10, 19, 70)
        # orders of magnitude of the parameters of models 7 and 8, which are not those of the power law
        compare("2D, rheology $r", model(; rheology_model = r), r == 8 ? LayerProperties(; ((k => getfield(layer_properties(), k)) for k in fieldnames(LayerProperties))...,
            layer_activation_energy = fill(1e-3, 4), layer_activation_volume = fill(1e-5, 4)) : layer_properties())
    end
    compare("2D, linear, one viscosity", model(; use_nonlinear_method = false, max_viscosity = 1.001e18))
    compare("2D, depth dependent, harmonic mean", model(; use_pressure_in_rheology = false, air_layer_thickness = 20e3, use_viscosity_harmonic_mean = true))
    compare("2D, healing and shear heating", model(; use_strain_healing = true, strain_healing_rate = 1e-13, use_shear_heating = true))
    compare("2D, reactions", model(), layer_properties(; reactions))
    compare("2D, magmatism", model(; melting...))
    compare("2D, refined, RK4", model(; refined...); rk4 = true)
    compare("2D, periodic, Euler", model(; periodic_boundary = true))
    compare("2D, periodic, RK4", model(; periodic_boundary = true); rk4 = true)
    compare("ring, Euler", model(; ring...))
    compare("ring, RK4, reactions", model(; ring...), layer_properties(; reactions); rk4 = true)
    compare("3D, Euler", three())
    compare("3D, RK4, healing and shear heating", three(; use_strain_healing = true, strain_healing_rate = 1e-13, use_shear_heating = true); rk4 = true)
    compare("3D, periodic, RK4", three(; periodic_boundary = true); rk4 = true)
    compare("3D, magmatism", three(; melting...))
    compare("3D, refined", three(; x_nodes = stretch(17, 800e3), y_nodes = stretch(7, 200e3), z_nodes = [stretch(13, 300e3)[1:12] .- 300e3; 0.0]))
    PETSc.finalize(P)
end
main()
exit(FAILED[] ? 1 : 0)
