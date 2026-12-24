# Runs a scenario of Mandyoc; called by bin/mandyocjll on each rank (included by Mandyocjll.jl).
using Printf

# options that change the result and have not been ported yet: stop instead of ignoring them
function check_unsupported(d)
    on(k) = lowercase(get(d, k, "false")) in ("true", "on")
    # as in the C++ code, where "variable" (its default) is no longer available and stops the run
    get(d, "viscosity_per_element", "variable") == "constant" ||
        error("use viscosity_per_element = constant (variable, the default of Mandyoc, is no longer available)")
    on("interfaces_from_ascii") || error("use interfaces_from_ascii = True")
    # >>> WINKLER: parameters of the kinematic basal correction of geojobueno/mandyoc@winkler_kin, replaced
    for k in ("c_winkler", "theta_winkler", "N_basal_vel_smooth", "wink_layer_n", "wink_visc_factor")
        haskey(d, k) && error("$k belonged to the former kinematic basal correction and was removed. Use winkler_foundation = True, " *
            "winkler_delta_rho and winkler_theta, with bot_normal_velocity = free (docs/parameters.md)")
    end
    # <<< WINKLER
end

"""
nondimensionalization = True: the C++ code solves the equations in units of the depth, the maximum viscosity,
the gravity, the mantle density and the diffusivity, and mixes these units with years in the time step, time_max
and the times of the input files (bug 27). The change of units does not change the solution, so here the equations
are solved in SI units, as without the option, and only the scales are written (dimensional_convertion.txt).
The tolerance denok, which depends on the units, is converted (run_scenario), and so is the extra g of the FSSA
term of fssa_legacy (bug 7).
"""
function nondimensional_scales(d, m::ModelParameters)
    h0, visc0 = m.domain_depth, parse(Float64, get(d, "viscosity_max", "1e25"))   # visc_MAX before the 1.0001 factor
    g0, rho0, kappa0 = m.gravity_acceleration, m.mantle_density, m.thermal_diffusivity
    return (; h0, visc0, g0, rho0, kappa0, veloc0 = rho0 * g0 * h0^2 / visc0)
end

function write_dimensional_scales(sc, folders, say)
    text = @sprintf("depth %g\nviscosity %g\ngravity %g\ndensity %g\ndiffusivity %g\n", sc.h0, sc.visc0, sc.g0, sc.rho0, sc.kappa0)
    foreach(f -> write(joinpath(f, "dimensional_convertion.txt"), text), unique(abspath.(folders)))
    say("nondimensionalization = True: solved in SI units (same solution, outputs in SI units); scales in dimensional_convertion.txt")
end

"""
mesh_from_ascii = True (new): the nodes of a mesh refined in x, y or z are read from x_nodes.txt, y_nodes.txt (3D)
and z_nodes.txt, one coordinate (m) per line, increasing: x from 0 to lx, y from 0 to ly, z from -lz to 0 (as the
z of the outputs). A missing file keeps that direction uniform. Their numbers of nodes must be nx, ny and nz.
Returns the keywords of ModelParameters.
"""
function read_mesh_nodes(d, dir)
    lowercase(get(d, "mesh_from_ascii", "false")) == "true" || return (;)
    dims = parse(Int, get(d, "dimensions", "2"))
    out = Pair{Symbol, Vector{Float64}}[]
    for (a, n, lo, hi) in (("x", "nx", 0.0, parse(Float64, d["lx"])), ("y", "ny", 0.0, parse(Float64, get(d, "ly", "0"))),
        ("z", "nz", -parse(Float64, d["lz"]), 0.0))
        (a == "y" && dims != 3) && continue
        file = joinpath(dir, "$(a)_nodes.txt")
        isfile(file) || continue
        v = [parse(Float64, first(split(l))) for l in eachline(file) if !isempty(strip(l)) && !startswith(strip(l), "#")]
        length(v) == parse(Int, first(split(d[n]))) || error("$(a)_nodes.txt has $(length(v)) nodes, but $n = $(d[n])")
        all(diff(v) .> 0) || error("$(a)_nodes.txt: the coordinates must increase")
        (isapprox(v[1], lo; atol = 1e-6 * (hi - lo)) && isapprox(v[end], hi; atol = 1e-6 * (hi - lo))) ||
            error("$(a)_nodes.txt must go from $lo to $hi m (found $(v[1]) to $(v[end]))")
        v[1], v[end] = lo, hi
        push!(out, Symbol("$(a)_nodes") => v)
    end
    return NamedTuple(out)
end

"-seed and -strain_seed: initial strain of the given layers (parse_options and reader in the C++ code)."
function apply_seeds!(layers, seeds, strains, say)
    isempty(seeds) && (isempty(strains) || error("specify the seed layers with -seed (required by -strain_seed)"); return)
    if isempty(strains)
        say("Using the default value 0.5 for -strain_seed (all seed layers)")
        strains = fill(0.5, length(seeds))
    end
    length(seeds) == length(strains) || error("-seed and -strain_seed must have the same number of values")
    n = length(layers.layer_density)
    for (l, s) in zip(seeds, strains)
        0 <= l < n || error("-seed: layer $l does not exist (interfaces.txt has layers 0 to $(n - 1))")
        if layers.layer_weakening_seed[l+1] >= 0
            say("seed layer: $l - using the weakening_seed of interfaces.txt ($(layers.layer_weakening_seed[l+1])) instead of $s")
        else
            layers.layer_weakening_seed[l+1] = s
            say("seed layer: $l - strain: $s")
        end
    end
end

"Number of different libmpi in the process."
loaded_mpi_libraries() = length(unique(realpath.(filter(l -> isfile(l) && occursin(r"^libmpi\.so", basename(l)), Libdl.dllist()))))

function run_scenario(dir, out; seeds = Int[], strain_seeds = Float64[], h_air = nothing, Px = -1, Py = -1, Pz = -1, petsc_options = String[],
    restart = nothing)
    UZAWA_MONITOR[] = "-uzawa_monitor" in petsc_options                # an option of mandyocjll, not of PETSc
    ASSEMBLY_SETVALUES[] = "-assembly_setvalues" in petsc_options      # also of mandyocjll (3D, stokes3d.jl)
    ASSEMBLY_CPU[] = "-assembly_cpu" in petsc_options                  # also of mandyocjll (3D GPU, stokes3d.jl)
    # also of mandyocjll (GPU, choose_matrix_free! in matrix_free.jl); nothing: automatic
    matrix_free = "-no_matrix_free" in petsc_options ? false : "-matrix_free" in petsc_options ? true : nothing
    particles_cpu = "-particles_cpu" in petsc_options                  # also of mandyocjll (GPU, gpu_particles.jl)
    petsc_options = filter(o -> !(o in ("-uzawa_monitor", "-assembly_setvalues", "-assembly_cpu", "-particles_cpu", "-matrix_free", "-no_matrix_free")), petsc_options)
    ivec = findfirst(==("-dm_vec_type"), petsc_options)               # read by mandyocjll (no DMSetFromOptions)
    DM_VEC_TYPE[] = ivec === nothing || ivec == length(petsc_options) ? "standard" : petsc_options[ivec+1]
    PETSc.initialize(P; options = petsc_options); comm = MPI.COMM_WORLD; rank, np = MPI.Comm_rank(comm), MPI.Comm_size(comm)
    say(args...) = rank == 0 && (println(args...); flush(stdout))
    np > 1 && Sys.islinux() && loaded_mpi_libraries() > 1 && say("warning: two MPI libraries are loaded (HDF5_jll brings its own), and ",
        "MUMPS may crash with more than one rank: run `make petsc` and `make` (HDF5 in docs/installation.md)")
    restart === nothing && rank == 0 && check_output_folder(out)     # a restart appends to the outputs
    MPI.Barrier(comm)
    d = read_param_file(joinpath(dir, "param.txt")); check_unsupported(d)
    report_ignored_options(d, interface_keys(joinpath(dir, "interfaces.txt")), say)
    overrides = h_air === nothing ? (;) : (; air_layer_thickness = h_air)
    overrides = (; overrides..., read_mesh_nodes(d, dir)...)        # mesh_from_ascii: refined mesh
    m = ModelParameters(d; fssa_legacy = lowercase(get(d, "fssa_legacy", "false")) == "true", Px, Py, Pz, overrides...)
    if lowercase(get(d, "nondimensionalization", "false")) == "true"
        # denok bounds the squared divergence of the velocity integrated on the elements (G^T v): in the C++ code it
        # is in units of veloc0*h0 in 2D (m2/s) and of veloc0*h0^2 in 3D (m3/s), so it is converted to SI units
        sc = nondimensional_scales(d, m)
        unit = sc.veloc0 * sc.h0^(m.dimensions - 1)
        m = ModelParameters(d; fssa_legacy = m.fssa_legacy, Px, Py, Pz, overrides...,
            uzawa_residual_tolerance = m.uzawa_residual_tolerance * unit^2, fssa_legacy_gravity_unit = 1 / sc.g0)
    end
    # denok bounds the squared divergence (G^T v) in SI units: a large value stops the Uzawa iterations at once (bug 28)
    # in 3D G^T v has one more length (m3/s), so the bound grows with the square of the element size
    denok_warning = m.dimensions == 3 ? 1e-10 * min_element_dz(m)^2 : 1e-10
    m.uzawa_residual_tolerance > denok_warning && say(@sprintf("warning: denok = %g (SI units) may leave the velocity compressible; tapIOca uses 1e-14 in 2D", m.uzawa_residual_tolerance))
    m.use_pressure_in_rheology || h_air !== nothing || error("specify the thickness of the air layer with -h_air (depth dependent rheology)")
    layers = read_interfaces(joinpath(dir, "interfaces.txt"), m, d)
    layers.reactions === nothing || say("metamorphic reactions in the layers " * join((l - 1 for l in eachindex(layers.layer_density) if
        has_reaction(layers.reactions, l, layers.layer_density[l])), ", ") * (any(!isnothing, layers.reactions.layer_table) ?
        @sprintf(" (mantle of the tables: %g kg/m3)", layers.reactions.reference_density) : ""))
    three = m.dimensions == 3
    OUTPUT_ATTRIBUTES[] = geometry_attributes(m)
    if is_annulus(m)
        say(@sprintf("annulus: radii %.6g to %.6g km, %.6g degrees%s", inner_radius(m) / 1e3, m.outer_radius / 1e3, rad2deg(angular_span(m)),
            full_annulus(m) ? " (full ring, periodic" * (rotation_pinned(m) ? ", net rotation removed)" : ")") : ""))
    end
    mesh = (three ? "$(m.Nx) x $(m.Ny) x $(m.Nz)" : "$(m.Nx) x $(m.Nz)") * (uniform_mesh(m) ? "" :
        @sprintf(" (refined: smallest element %.4g x %s%.4g m)", min_element_dx(m), three ? @sprintf("%.4g x ", min_element_dy(m)) : "", min_element_dz(m)))
    say("mandyocjll: $np MPI rank(s), mesh $mesh, $(particles_per_element(m)) particles per element")
    m.winkler_foundation && say(@sprintf("Winkler foundation at the base: winkler_delta_rho = %g kg/m3, winkler_theta = %g",
        m.winkler_delta_rho, m.winkler_theta))                       # WINKLER
    choose_matrix_free!(m, np, matrix_free, say)
    choose_gpu_particles!(m, particles_cpu, say)
    apply_seeds!(layers, seeds, strain_seeds, say)
    on(k) = lowercase(get(d, k, "false")) == "true"; num(k, x) = parse(Float64, get(d, k, string(x)))
    T_initial = Int(num("T_initial", 0))
    T0 = on("temperature_from_ascii") ? read_ascii_field(joinpath(dir, "input_temperature_0.txt")) :
        three ? [initial_temperature(m, T_initial, i, j, k) for k in 0:m.Nz-1 for j in 0:m.Ny-1 for i in 0:m.Nx-1] :
        [initial_temperature(m, T_initial, i, k) for k in 0:m.Nz-1 for i in 0:m.Nx-1]
    mask = on("bcv_extern") ? read_ascii_field(joinpath(dir, "bcv_0.txt")) : nothing       # 1 = free, 0 = fixed
    # nodal fields of the ascii files: x first, then y (3D), then z
    node(i, k) = k * m.Nx + i; node(i, j, k) = (k * m.Ny + j) * m.Nx + i
    velocity_mask = mask === nothing ? nothing : three ? (i, j, k) -> Tuple(mask[3node(i, j, k)+c] for c in 1:3) :
        (i, k) -> (mask[2node(i, k)+1], mask[2node(i, k)+2])
    velocity_changes = on("variable_bcv") ? read_scale_bcv(joinpath(dir, "scale_bcv.txt")) : Tuple{Float64, Float64}[]
    V0 = on("velocity_from_ascii") ? read_ascii_field(joinpath(dir, "input_velocity_0.txt")) : zeros((three ? 3m.Ny : 2) * m.Nx * m.Nz)
    velocity_files = on("multi_velocity") ? read_multi_velocity(joinpath(dir, "multi_veloc.txt")) : Float64[]   # mv_time
    velocity_file = 0                                                # i_veloc - 1
    random_strain = num("random_initial_strain", 0.0)
    initial_strain(x, z, l) = random_strain * (unit_random(m.random_seed, position_id(x, z), 3) + 0.5)
    # the periodic DMDA has a different node spacing, and the native location of PETSc assumes a uniform mesh
    location = m.periodic_boundary || !uniform_mesh(m) ? :shim : :native
    s = three ? Model3D(m, layers; temperature = (i, j, k) -> T0[node(i, j, k)+1], velocity = (i, j, k) -> Tuple(V0[3node(i, j, k)+c] for c in 1:3),
            velocity_mask, initial_strain = (x, y, z, l) -> random_strain * (unit_random(m.random_seed, position_id(x, y, z), 3) + 0.5)) :
        Model(m, layers; temperature = (i, k) -> T0[node(i, k)+1], velocity = (i, k) -> (V0[2node(i, k)+1], V0[2node(i, k)+2]), location, initial_strain, velocity_mask)
    surface = Surface(d, m, layers, dir)
    surface === nothing || say("surface: " * join(size(surface.z), " x ") * " points" * (surface.processes ? ", sp_mode = $(surface.mode)" : ""))
    extraction = m.use_magmatism && m.use_melt_extraction && surface !== nothing ? MeltExtraction() : nothing
    m.use_magmatism && m.use_melt_extraction && surface === nothing &&
        say("magmatism_extraction = on needs sp_surface_tracking = True: the melt is not extracted (as in the C++ code)")
    if rank == 0 && abspath(out) != abspath(dir)                     # tapIOca reads param.txt from the output folder
        mkpath(out); cp(joinpath(dir, "param.txt"), joinpath(out, "param.txt"); force = true)
    end
    rank == 0 && on("nondimensionalization") && write_dimensional_scales(nondimensional_scales(d, m), (dir, out), say)
    MPI.Barrier(comm)
    OUTPUT_FORMAT[] = on("netcdf_output") ? :netcdf : :zarr      # one <variable>.nc instead of <variable>.zarr
    w = OutputWriter(out; export_thermal_diffusivity = on("export_thermal_diffusivity"), export_lithology = on("export_lithology"),
        write_particles = on("print_step_files"), magmatism = m.use_magmatism)
    step_max, time_max = Int(num("step_max", 1e9)), num("time_max", 1e30) * SECONDS_PER_YEAR
    step_print = Int(num("step_print", 10)); initial_print_step = Int(num("initial_print_step", 0))
    initial_print_max_time = num("initial_print_max_time", 1e6) * SECONDS_PER_YEAR
    # checkpoints (checkpoint.jl): every snapshot_interval years (0: none), the last snapshot_files kept
    snapshot_interval, snapshot_files = num("snapshot_interval", 0.0), Int(num("snapshot_files", 2))
    start = MPI.Wtime()
    state = RunState(velocity_changes_left = length(velocity_changes), velocity_files_left = length(velocity_files))
    if restart === nothing
        initial_velocity!(s)
        say(@sprintf("step 0: %d nonlinear iterations, %.1f s", s.nonlinear_iterations, MPI.Wtime() - start))
        write_output!(w, s, 0; surface)
        state.next_snapshot_time = snapshot_interval > 0 ? snapshot_interval : Inf
    else
        state = read_checkpoint!(checkpoint_folder(restart, out), s, surface, extraction, w, say; location)
        while length(velocity_changes) > state.velocity_changes_left; popfirst!(velocity_changes); end
        while length(velocity_files) > state.velocity_files_left; popfirst!(velocity_files); end
        velocity_file = state.velocity_file
        # snapshot_interval of param.txt (it may have changed) from the time of the checkpoint on
        state.next_snapshot_time = snapshot_interval > 0 ? (floor(s.time / SECONDS_PER_YEAR / snapshot_interval) + 1) * snapshot_interval : Inf
    end
    warned_above_top = state.warned_above_top
    for step in state.first_step:step_max
        s.time + s.time_step_seconds <= time_max || break
        dt = s.time_step_seconds
        # as in the C++ code, the time compared is that of the end of the step, and one change is applied per step
        if !isempty(velocity_changes) && s.time + dt > velocity_changes[1][1] * 1e6 * SECONDS_PER_YEAR
            (t, scale) = popfirst!(velocity_changes)
            rescale_velocity!(s, scale)
            say("velocity multiplied by $scale ($t Myr)")
        end
        # multi_veloc_change, after rescaleVeloc: the next input_velocity_<n>.txt (as in the C++ code, it replaces
        # the boundary values, including a factor of scale_bcv.txt applied before)
        if !isempty(velocity_files) && s.time + dt > velocity_files[1] * 1e6 * SECONDS_PER_YEAR
            t = popfirst!(velocity_files)
            field = nothing
            if on("velocity_from_ascii")
                velocity_file += 1
                say("Reading input_velocity_$velocity_file.txt ($t Myr)")
                Vn = read_ascii_field(joinpath(dir, "input_velocity_$velocity_file.txt"))
                field = three ? (i, j, k) -> Tuple(Vn[3node(i, j, k)+c] for c in 1:3) : (i, k) -> (Vn[2node(i, k)+1], Vn[2node(i, k)+2])
            end
            replace_velocity!(s, field)
        end
        surface === nothing || update_surface_conditions!(surface, (s.time + dt) / SECONDS_PER_YEAR, say)
        step_start = MPI.Wtime()
        step!(s; surface)
        added, removed = log_stage("PartAddRem") do
            three ? add_remove_particles3!(m, s.particle_swarm, step) : add_remove_particles!(m, s.particle_swarm, s.da_Veloc, step; location)
        end
        surface === nothing || surface_step!(surface, m, s.layers, s.particle_swarm, dt)
        every = initial_print_step > 0 && s.time < initial_print_max_time ? initial_print_step : step_print
        if step % every == 0
            # as in the C++ code, the melt is extracted only at the output steps
            extraction === nothing || extract_melt!(extraction, s, surface, say)
        end
        if surface !== nothing && !warned_above_top && maximum(surface.z) > 0
            # the C++ code drops the points of its surface swarm that leave the mesh; here they are kept
            say(@sprintf("warning: the surface is above the top of the model (z = %.4g m)", maximum(surface.z))); warned_above_top = true
        end
        step % every == 0 && log_stage(() -> write_output!(w, s, step; surface), "Saida")
        n = MPI.Allreduce(Int(LibPETSc.DMSwarmGetLocalSize(P, s.particle_swarm)), +, comm)
        say(@sprintf("step %d: t = %.4g yr, dt = %.4g yr, %d nonlinear iterations, %d particles (+%d -%d), %.2f s", step, s.time / SECONDS_PER_YEAR,
            dt / SECONDS_PER_YEAR, s.nonlinear_iterations, n, added, removed, MPI.Wtime() - step_start))
        if s.time / SECONDS_PER_YEAR >= state.next_snapshot_time
            state.velocity_changes_left, state.velocity_files_left = length(velocity_changes), length(velocity_files)
            state.velocity_file, state.warned_above_top = velocity_file, warned_above_top
            while state.next_snapshot_time <= s.time / SECONDS_PER_YEAR; state.next_snapshot_time += snapshot_interval; end
            seconds = write_checkpoint(out, step, s, surface, extraction, w, state; keep = snapshot_files)
            say(@sprintf("checkpoint of step %d written (%.1f s)", step, seconds))
        end
    end
    say(@sprintf("done: %.1f s, %.2f s of them writing the outputs (%d times)", MPI.Wtime() - start, w.seconds, length(w.times)))
    PETSc.finalize(P)
end
