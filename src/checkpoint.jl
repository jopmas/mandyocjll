# Checkpoints and restart (not in the C++ code of ggciag/mandyoc yet; its branch wip_feat_restart saves an HDF5
# snapshot with the same contents). Include after output.jl and before main.jl.
#
# A checkpoint is a folder checkpoint_<step> in the output folder, written every snapshot_interval years
# (param.txt; the last snapshot_files are kept) and read with `mandyocjll -restart <folder>` or `-restart last`:
#   checkpoint.txt       the state of the run (step, time, time step, counters of the files of changes in time, ...)
#   fields/<name>        the vectors of the meshes in natural order (x first), so the run can restart with any
#                        number of ranks
#   particles/r<n>/<f>   the particles of rank n, all the fields of the swarm
#   surface/, fastscape/ the surface and the state of FastScape
#   writer/              the times and steps of the outputs already written
# The arrays are zarr v2 (one zlib chunk each), so they can also be read with xarray or zarr in Python.
# A checkpoint is written to checkpoint_<step>.tmp and renamed when complete.

const CHECKPOINT_PREFIX = "checkpoint_"

"State of the time loop of run_scenario that the meshes and particles do not keep."
Base.@kwdef mutable struct RunState
    first_step::Int = 1                  # first step of the loop (1, or the step after the checkpoint)
    velocity_changes_left::Int = 0       # entries of scale_bcv.txt not applied yet
    velocity_files_left::Int = 0         # entries of multi_veloc.txt not applied yet
    velocity_file::Int = 0               # index of the last input_velocity_<n>.txt read
    warned_above_top::Bool = false
    next_snapshot_time::Float64 = Inf    # (yr)
end

# ---- arrays (one chunk each) ------------------------------------------------------------
function write_checkpoint_array(dir, name, data::AbstractArray{T}, level) where {T}
    a = ZarrArray(name, T, ["n"], [max(length(data), 1)], Dict{String, Any}())
    mkpath(joinpath(dir, name))
    write_atomic(joinpath(dir, name, ".zarray"), zarray_json(a, [length(data)], level))
    write_atomic(joinpath(dir, name, ".zattrs"), zattrs_json(a))
    # not write_chunk, which with netcdf_output = True keeps the data for a NetCDF file instead of writing them
    isempty(data) || write_atomic(joinpath(dir, name, "0"), zlib_compress(convert(Array{T}, data), level))
end

function read_checkpoint_array(dir, name, ::Type{T}, n) where {T}
    out = Vector{T}(undef, n)
    n == 0 && return out
    raw = read(joinpath(dir, name, "0"))
    len = Ref{Culong}(sizeof(out))
    r = ccall((:uncompress, Zlib_jll.libz), Cint, (Ptr{Cvoid}, Ref{Culong}, Ptr{Cvoid}, Culong), out, len, raw, length(raw))
    r == 0 && len[] == sizeof(out) || error("checkpoint: cannot read $name in $dir")
    return out
end

# ---- what is saved -------------------------------------------------------------------------
"Vectors of the model saved in a checkpoint: (name, vector, mesh, dof)."
function checkpoint_vectors(s)
    dv = s.m.dimensions == 3 ? 3 : 2
    v = Any[("temperature", s.temperature, s.da_Thermal, 1), ("velocity", s.velocity, s.da_Veloc, dv),
        ("velocity_next", s.velocity_next, s.da_Veloc, dv), ("pressure", s.pressure, s.da_Veloc, dv),
        ("pressure_thermal_mesh", s.pressure_thermal_mesh, s.da_Thermal, 1),
        ("velocity_bc_values", s.stokes.velocity_bc_values, s.da_Veloc, dv)]
    for n in fieldnames(MeshFields); push!(v, (String(n), getfield(s.fields, n), s.da_Thermal, 1)); end
    return v
end

"Fields of the particles saved in a checkpoint: (name, type, values per particle)."
particle_checkpoint_fields(m) = vcat([(PIC_COORDINATES, Float64, m.dimensions == 3 ? 3 : 2)],
    [(n, t == LibPETSc.PETSC_INT ? PInt : Float64, 1) for (n, t) in SWARM_FIELDS], [(n, Float64, 1) for n in melt_field_names(m)])

gather_vector(m, vec, da, dof, root) = m.dimensions == 3 ? gather_field3(vec, da, dof, m.Nx, m.Ny, m.Nz, root) :
    gather_field(vec, da, dof, m.Nx, m.Nz, root)

"Fills `vec` from a saved array in natural order (dof, x, [y,] z)."
function fill_from_natural!(m, vec, da, dof, a)
    if m.dimensions == 3
        A = reshape(a, dof, m.Nx, m.Ny, m.Nz)
        fill_field3!(vec, da, (i, j, k) -> dof == 1 ? A[1, i+1, j+1, k+1] : ntuple(c -> A[c, i+1, j+1, k+1], dof), dof)
    else
        A = reshape(a, dof, m.Nx, m.Nz)
        fill_field!(vec, da, (i, k) -> dof == 1 ? A[1, i+1, k+1] : ntuple(c -> A[c, i+1, k+1], dof), dof)
    end
    return vec
end

# ---- writing --------------------------------------------------------------------------------
"""
Writes the checkpoint of the end of `step` in the output folder `out` and keeps the last `keep` checkpoints.
`state` and the lists of changes in time give the counters of the loop of run_scenario.
"""
function write_checkpoint(out, step, s, sf, extraction, w::OutputWriter, state::RunState; keep = 2, level = 1)
    comm = MPI.COMM_WORLD; rank, np = MPI.Comm_rank(comm), MPI.Comm_size(comm); m = s.m
    start = MPI.Wtime()
    final = joinpath(out, CHECKPOINT_PREFIX * string(step)); tmp = final * ".tmp"
    rank == 0 && (rm(tmp; force = true, recursive = true); mkpath(tmp))
    MPI.Barrier(comm)
    # meshes: each vector gathered and written by one rank
    for (n, (name, vec, da, dof)) in enumerate(checkpoint_vectors(s))
        a = gather_vector(m, vec, da, dof, (n - 1) % np)
        a === nothing || write_checkpoint_array(tmp, "fields/$name", a, level)
    end
    melt_position = global_shallowest_melt(s)      # of the melt not extracted yet
    # particles: each rank its own
    counts = MPI.Gather(Int(LibPETSc.DMSwarmGetLocalSize(P, s.particle_swarm)), comm; root = 0)
    for (name, T, _) in particle_checkpoint_fields(m)
        # write = false: the copy of the particles on the GPU remains valid
        with_field(a -> write_checkpoint_array(tmp, "particles/r$rank/$name", a, level), s.particle_swarm, name, T; write = false)
    end
    if rank == 0
        lines = ["# checkpoint of mandyocjll; restart with: mandyocjll -restart $(basename(final))",
            "step = $step", "time = $(repr(s.time))", "time_step_seconds = $(repr(s.time_step_seconds))",
            "dimensions = $(m.dimensions)", "nx = $(m.Nx)", "ny = $(m.Ny)", "nz = $(m.Nz)", "ranks = $np",
            "pint_bytes = $(sizeof(PInt))", "first_velocity_computed = $(s.first_velocity_computed)",
            "computed_min_viscosity = $(repr(s.range.computed_min_viscosity))",
            "computed_max_viscosity = $(repr(s.range.computed_max_viscosity))",
            "velocity_changes_left = $(state.velocity_changes_left)", "velocity_files_left = $(state.velocity_files_left)",
            "velocity_file = $(state.velocity_file)", "warned_above_top = $(state.warned_above_top)",
            "next_snapshot_time = $(repr(state.next_snapshot_time))",
            "previous_melt_volume = $(extraction === nothing ? 0.0 : repr(extraction.previous_melt_volume))",
            "shallowest_melt = $(join(repr.(melt_position), ','))",
            "writer_outputs = $(length(w.times))", "writer_seconds = $(repr(w.seconds))"]
        append!(lines, ["particles_r$(r-1) = $(counts[r])" for r in 1:np])
        # >>> WINKLER: p0 and the basal displacement h (the same on all ranks)
        if m.winkler_foundation
            push!(lines, "winkler_reference_pressure = $(repr(s.stokes.winkler_reference_pressure))")
            write_checkpoint_array(tmp, "winkler/displacement", s.stokes.winkler_displacement, level)
        end
        # <<< WINKLER
        if sf !== nothing
            append!(lines, ["surface_points = $(length(sf.z))", "surface_x = $(length(sf.x))", "surface_y = $(length(sf.y))",
                "active_sediment_layer = $(sf.active_sediment_layer)", "sedimentation_rate = $(repr(sf.sedimentation_rate))",
                "sea_level = $(repr(sf.sea_level))", "sediment_layer_changes_left = $(length(sf.sediment_layer_changes))",
                "sedimentation_rate_changes_left = $(length(sf.sedimentation_rate_changes))",
                "base_level_changes_left = $(length(sf.base_level_changes))"])
            write_checkpoint_array(tmp, "surface/x", sf.x, level); write_checkpoint_array(tmp, "surface/y", sf.y, level)
            write_checkpoint_array(tmp, "surface/z", vec(sf.z), level)
            if sf.fastscape !== nothing
                fs = sf.fastscape; nn = fs.nx * fs.ny
                h, b, f = zeros(nn), zeros(nn), zeros(nn)
                fs_copy_h!(h); fs_copy_basement!(b); fs_copy_f!(f)
                for (name, a) in (("previous", fs.previous), ("h", h), ("basement", b), ("silt_fraction", f))
                    write_checkpoint_array(tmp, "fastscape/$name", a, level)
                end
            end
        end
        write_checkpoint_array(tmp, "writer/times", w.times, level); write_checkpoint_array(tmp, "writer/steps", w.steps, level)
        write_atomic(joinpath(tmp, "checkpoint.txt"), join(lines, "\n") * "\n")
    end
    MPI.Barrier(comm)
    if rank == 0
        rm(final; force = true, recursive = true); mv(tmp, final)
        old = sort(filter(d -> occursin(Regex("^$(CHECKPOINT_PREFIX)\\d+\$"), d), readdir(out)); by = d -> parse(Int, d[length(CHECKPOINT_PREFIX)+1:end]))
        foreach(d -> rm(joinpath(out, d); recursive = true), old[1:end-min(keep, length(old))])
    end
    MPI.Barrier(comm)
    return MPI.Wtime() - start
end

# ---- reading --------------------------------------------------------------------------------
"The folder of a checkpoint: `last` is the checkpoint of the largest step in the output folder."
function checkpoint_folder(spec, out)
    if spec == "last"
        found = filter(d -> occursin(Regex("^$(CHECKPOINT_PREFIX)\\d+\$"), d), readdir(out))
        isempty(found) && error("-restart last: no $(CHECKPOINT_PREFIX)<step> folder in $out")
        return joinpath(out, found[argmax([parse(Int, d[length(CHECKPOINT_PREFIX)+1:end]) for d in found])])
    end
    dir = isabspath(spec) ? spec : isdir(joinpath(out, spec)) ? joinpath(out, spec) : abspath(spec)
    isfile(joinpath(dir, "checkpoint.txt")) || error("-restart $spec: $dir is not a checkpoint (no checkpoint.txt)")
    return dir
end

"""
Restores the model, the surface, the extraction, the writer and the loop state from the checkpoint `dir`
(the model and the surface were built from the inputs as in a new run). Returns the RunState.
"""
function read_checkpoint!(dir, s, sf, extraction, w::OutputWriter, say; location = :shim)
    comm = MPI.COMM_WORLD; rank, np = MPI.Comm_rank(comm), MPI.Comm_size(comm); m = s.m
    d = read_param_file(joinpath(dir, "checkpoint.txt")); g(k) = d[k]; gi(k) = parse(Int, g(k)); gf(k) = parse(Float64, g(k))
    (gi("dimensions"), gi("nx"), gi("ny"), gi("nz")) == (m.dimensions, m.Nx, m.Ny, m.Nz) ||
        error("checkpoint $dir: its mesh is not the mesh of param.txt")
    gi("pint_bytes") == sizeof(PInt) || error("checkpoint $dir: written with another PetscInt size")
    (haskey(d, "surface_points")) == (sf !== nothing) || error("checkpoint $dir: sp_surface_tracking differs from the run")
    # meshes
    for (name, vec, da, dof) in checkpoint_vectors(s)
        n = dof * m.Nx * m.Nz * (m.dimensions == 3 ? m.Ny : 1)
        fill_from_natural!(m, vec, da, dof, read_checkpoint_array(dir, "fields/$name", Float64, n))
    end
    # particles: with the number of ranks of the checkpoint, each rank reads its own file (the same partition of the
    # mesh); otherwise each rank reads all the files and keeps the particles of its elements, because the migration
    # of DMSwarm only reaches the neighbor ranks
    saved = gi("ranks"); fields = particle_checkpoint_fields(m); d3 = m.dimensions == 3
    if saved == np
        n = gi("particles_r$rank")
        data = [read_checkpoint_array(dir, "particles/r$rank/$name", T, c * n) for (name, T, c) in fields]
    else
        xs, zs = d3 ? element_ranges3(m, s.da_Veloc)[[1, 3]] : particle_elements(m, s.da_Veloc, location)
        ys = d3 ? element_ranges3(m, s.da_Veloc)[2] : 0:0
        data = [Vector{T}() for (_, T, _) in fields]
        for r in 0:saved-1
            n = gi("particles_r$r")
            n == 0 && continue
            coor = read_checkpoint_array(dir, "particles/r$r/$PIC_COORDINATES", Float64, (d3 ? 3 : 2) * n)
            keep = findall(1:n) do p
                d3 ? (locate_x(m, coor[3p-2])[1] in xs && locate_y(m, coor[3p-1])[1] in ys && locate_z(m, coor[3p])[1] in zs) :
                    (locate_x(m, coor[2p-1])[1] in xs && locate_z(m, coor[2p])[1] in zs)
            end
            for (q, (name, T, c)) in enumerate(fields)
                a = q == 1 ? coor : read_checkpoint_array(dir, "particles/r$r/$name", T, c * n)
                append!(data[q], c == 1 ? a[keep] : vec(reshape(a, c, n)[:, keep]))
            end
        end
        n = length(data[2])
    end
    swarm_to_host!(s.particle_swarm)
    LibPETSc.DMSwarmSetLocalSizes(P, s.particle_swarm, PInt(n), PInt(4))
    for (q, (name, T, _)) in enumerate(fields)
        with_field(a -> (a .= data[q]; nothing), s.particle_swarm, name, T)
    end
    swarm_to_host!(s.particle_swarm)
    LibPETSc.DMSwarmMigrate(P, s.particle_swarm, LibPETSc.PETSC_TRUE)
    # model state
    s.time = gf("time"); s.time_step_seconds = gf("time_step_seconds"); s.first_velocity_computed = g("first_velocity_computed") == "true"
    s.range.computed_min_viscosity = gf("computed_min_viscosity"); s.range.computed_max_viscosity = gf("computed_max_viscosity")
    # surface and FastScape
    if sf !== nothing
        x = read_checkpoint_array(dir, "surface/x", Float64, gi("surface_x"))
        z = read_checkpoint_array(dir, "surface/z", Float64, gi("surface_points"))
        if sf isa Surface3D
            sf.z .= reshape(z, size(sf.z))
        else
            sf.x, sf.z = x, z
        end
        sf.active_sediment_layer = gi("active_sediment_layer"); sf.sedimentation_rate = gf("sedimentation_rate"); sf.sea_level = gf("sea_level")
        for (list, key) in ((sf.sediment_layer_changes, "sediment_layer_changes_left"),
            (sf.sedimentation_rate_changes, "sedimentation_rate_changes_left"), (sf.base_level_changes, "base_level_changes_left"))
            while length(list) > gi(key); popfirst!(list); end
        end
        if sf.fastscape !== nothing
            fs = sf.fastscape; nn = fs.nx * fs.ny
            fs.previous .= read_checkpoint_array(dir, "fastscape/previous", Float64, length(fs.previous))
            if rank == 0
                fs_init_h(read_checkpoint_array(dir, "fastscape/h", Float64, nn))      # also sets the basement to h
                fs_set_basement(read_checkpoint_array(dir, "fastscape/basement", Float64, nn))
                fs_init_f(read_checkpoint_array(dir, "fastscape/silt_fraction", Float64, nn))
            end
        end
    end
    extraction === nothing || (extraction.previous_melt_volume = gf("previous_melt_volume"))
    # checkpoints written before this entry existed: only the melt from now on gives the position
    haskey(d, "shallowest_melt") && (s.shallowest_melt = Tuple(parse.(Float64, split(d["shallowest_melt"], ','))))
    # >>> WINKLER
    if m.winkler_foundation
        haskey(d, "winkler_reference_pressure") || error("checkpoint $dir: written without winkler_foundation")
        s.stokes.winkler_reference_pressure = gf("winkler_reference_pressure")
        s.stokes.winkler_displacement .= read_checkpoint_array(dir, "winkler/displacement", Float64, winkler_basal_nodes(m))
    end
    # <<< WINKLER
    # outputs already written: the next ones are appended after them
    nw = gi("writer_outputs")
    w.times = read_checkpoint_array(dir, "writer/times", Float64, nw); w.steps = read_checkpoint_array(dir, "writer/steps", Int, nw)
    w.seconds = gf("writer_seconds")
    say("restart from $(basename(dir)): step $(gi("step")), t = $(s.time / SECONDS_PER_YEAR) yr, $(saved) rank(s) in the checkpoint")
    return RunState(; first_step = gi("step") + 1, velocity_changes_left = gi("velocity_changes_left"),
        velocity_files_left = gi("velocity_files_left"), velocity_file = gi("velocity_file"),
        warned_above_top = g("warned_above_top") == "true", next_snapshot_time = gf("next_snapshot_time"))
end
