# Particles on the GPU (csrc/particles.cu), in 2D and 3D: the update and the move of the particles, and their sums on the mesh.
# Included by rheology.jl. It is the default on the GPU (choose_gpu_particles!); -particles_cpu keeps the loops in Julia.
#
# The swarm of PETSc stays in the host, and the GPU has a copy of the fields it needs. Each field is up to date in the host, on the
# GPU or in both: with_field brings a field to the host before it is used, and the kernels take to the GPU those that changed there.
# So the nonlinear iterations move no particles between the two. With one rank and no particle out of the domain, neither does the
# move, except for the coordinates, used by the particle control.

struct GpuGrid
    start::NTuple{3, Cint}; size::NTuple{3, Cint}
end
"Same layout as Parameters in csrc/particles.cu."
struct GpuParticleParameters
    L::NTuple{3, Float64}; depth::Float64; offset::Float64; h::NTuple{3, Float64}
    outer_radius::Float64
    viscosities::NTuple{5, Float64}      # reference, min, max, min and max in use
    constant_pressure::Float64; air_thickness::Float64; temperature_difference::Float64; weakening::NTuple{2, Float64}
    healing::NTuple{3, Float64}          # rate, activation factor, reference temperature
    shear_heating_scale::Float64
    melting::NTuple{5, Float64}          # solidus: reference, dT/dP, dT/dX; entropy, heat capacity
    reactions::NTuple{6, Float64}        # reference density; eclogite: P, T, Clapeyron, width in P, smallest T
    dt::Float64
    nodes::NTuple{3, Ptr{Float64}}; layers::Ptr{Float64}; tables::Ptr{Float64}
    velocity::GpuGrid; thermal::GpuGrid
    N::NTuple{3, Cint}; dimensions::Cint
    flags::NTuple{14, Cint}
end
"Same layout as Arrays in csrc/particles.cu."
struct GpuParticleArrays
    coor::Ptr{Float64}; moved::Ptr{Float64}; layer::Ptr{Cint}
    fields::NTuple{6, Ptr{Float64}}      # viscosity, strain, strain rate, X, Phi, dPhi
    mesh::NTuple{5, Ptr{Float64}}        # V, V0, V1, T, P
    sums::Ptr{Float64}
end

"Array on the GPU that grows when needed."
mutable struct GpuBuffer
    p::Ptr{Cvoid}
    bytes::Int
end
GpuBuffer() = GpuBuffer(C_NULL, 0)
free!(b::GpuBuffer) = (b.p == C_NULL || gpu_check(ccall(dlsym_gpu(:mandyoc_gpu_free), Cint, (Ptr{Cvoid},), b.p), "cudaFree"); b.p = C_NULL; b.bytes = 0; nothing)

"No memory left on the GPU: the particles go back to the CPU."
struct GpuMemoryError <: Exception end
"Makes room for `bytes` in `b`; true if the contents were lost."
function reserve!(b::GpuBuffer, bytes; spare = 1.0)
    bytes <= b.bytes && return false
    free!(b)
    n = ceil(Int, bytes * spare); p = Ref{Ptr{Cvoid}}(C_NULL)
    ccall(dlsym_gpu(:mandyoc_gpu_alloc), Cint, (Ptr{Ptr{Cvoid}}, Csize_t), p, n) == 0 || throw(GpuMemoryError())
    b.p = p[]; b.bytes = n
    return true
end
function upload!(b::GpuBuffer, a::Array{T}; spare = 1.0) where {T}
    reserve!(b, max(sizeof(a), 8); spare)
    GC.@preserve a gpu_check(ccall(dlsym_gpu(:mandyoc_gpu_to_device), Cint, (Ptr{Cvoid}, Ptr{T}, Csize_t), b.p, a, sizeof(a)), "cudaMemcpy")
    return Ptr{T}(b.p)
end

mutable struct GpuParticleField
    type::DataType
    buffer::GpuBuffer
    on_gpu::Bool                         # the copy of the GPU is up to date
    on_host::Bool                        # and that of the host
end
GpuParticleField(T) = GpuParticleField(T, GpuBuffer(), false, true)
mutable struct GpuParticles
    swarm::Ptr{Cvoid}
    fields::Dict{String, GpuParticleField}
    moved::GpuBuffer
    mesh::NTuple{5, GpuBuffer}           # V, V0, V1, T, P
    sums::GpuBuffer
    nodes::NTuple{3, GpuBuffer}; layers::GpuBuffer; tables::GpuBuffer
    has_tables::Bool                     # the tables and the refined nodes are uploaded once
    host_sums::Vector{Float64}
end
const GPU_FIELD_NAMES = (PIC_COORDINATES, "layer", "geoq_fac", "strain_fac", "strain_rate_fac", MELT_FIELDS...)
GpuParticles(swarm) = GpuParticles(swarm.ptr, Dict(name => GpuParticleField(name == "layer" ? PInt : Float64) for name in GPU_FIELD_NAMES),
    GpuBuffer(), ntuple(_ -> GpuBuffer(), 5), GpuBuffer(), ntuple(_ -> GpuBuffer(), 3), GpuBuffer(), GpuBuffer(), false, Float64[])

const PARTICLES_ON_GPU = Ref(false)      # set by choose_gpu_particles!

"Why the particles have to stay on the CPU, or nothing."
function gpu_particles_obstacle(m)
    PInt === Cint || return "PETSc with 64-bit integers"
    isfile(GPU_LIBRARY[]) && Libdl.dlsym(Libdl.dlopen(GPU_LIBRARY[]), :mandyoc_gpu_update_particles; throw_error = false) !== nothing ||
        return "csrc/libmandyoc_gpu.so has no kernels for the particles (run make)"
    m.rheology_model in 0:10 || m.rheology_model in (19, 70) || return "unknown rheology_model"        # particle_viscosity stops the run
    m.rheology_model in (9, 19) && !m.use_nonlinear_method && m.max_viscosity > 1.01m.min_viscosity && return "rheology_model without non_linear_method"
    return nothing
end

"Sets PARTICLES_ON_GPU: with -dm_vec_type cuda, unless something prevents it or `cpu` (-particles_cpu)."
function choose_gpu_particles!(m, cpu, say)
    PARTICLES_ON_GPU[] = false; GPU_PARTICLES[] = nothing
    DM_VEC_TYPE[] == "cuda" || return
    reason = cpu ? "-particles_cpu" : gpu_particles_obstacle(m)
    PARTICLES_ON_GPU[] = reason === nothing
    say(reason === nothing ? "particles: on the GPU (-particles_cpu keeps them on the CPU)" : "particles: on the CPU ($reason)")
end

"The copy of the swarm on the GPU, made at the first use."
function gpu_particles(swarm)
    g = GPU_PARTICLES[]
    g isa GpuParticles && g.swarm == swarm.ptr && return g
    g isa GpuParticles && free!(g)
    sizes = (Ref{Cint}(0), Ref{Cint}(0))
    n = ccall(dlsym_gpu(:mandyoc_gpu_particle_sizes), Cint, (Ptr{Cint}, Ptr{Cint}), sizes[1], sizes[2])
    (sizes[1][], sizes[2][], n) == (sizeof(GpuParticleParameters), sizeof(GpuParticleArrays), length(GPU_LAYER_PROPERTIES) + 7) ||
        error("csrc/libmandyoc_gpu.so is from another version of mandyocjll (run make)")
    return GPU_PARTICLES[] = GpuParticles(swarm)
end
function free!(g::GpuParticles)
    foreach(free!, (g.moved, g.mesh..., g.sums, g.nodes..., g.layers, g.tables, (f.buffer for f in values(g.fields))...))
    foreach(f -> f.on_gpu = false, values(g.fields))
    g.has_tables = false
end

"""
Before the host uses the field `name` of the swarm (called by with_field): brings it from the GPU if needed. With `write`, the copy
of the GPU is no longer valid.
"""
function field_to_host!(g::GpuParticles, swarm, name, write)
    f = g.swarm == swarm.ptr ? get(g.fields, name, nothing) : nothing
    f === nothing && return
    if !f.on_host
        n = LibPETSc.DMSwarmGetLocalSize(petsclib, swarm)
        bs, type, p = LibPETSc.DMSwarmGetField(petsclib, swarm, name)
        e = ccall(dlsym_gpu(:mandyoc_gpu_to_host), Cint, (Ptr{Cvoid}, Ptr{Cvoid}, Csize_t), Ptr{Cvoid}(p), f.buffer.p, Int(bs) * n * sizeof(f.type))
        LibPETSc.DMSwarmRestoreField(petsclib, swarm, name, bs, type)
        gpu_check(e, "cudaMemcpy")
        f.on_host = true
    end
    write && (f.on_gpu = false)
    return
end
"Before PETSc adds, removes or migrates particles: all the fields to the host."
function swarm_to_host!(swarm)
    g = GPU_PARTICLES[]
    g === nothing || foreach(name -> field_to_host!(g, swarm, name, true), collect(keys(g.fields)))
end

"Address of the field on the GPU, for a kernel that reads it (`read`) and changes it (`write`)."
function field_on_gpu!(g::GpuParticles, swarm, name; read = true, write = false)
    f = g.fields[name]
    if read && !f.on_gpu
        with_field(a -> upload!(f.buffer, a; spare = 1.05), swarm, name, f.type; write = false)
    elseif !f.on_gpu
        n = Int(LibPETSc.DMSwarmGetLocalSize(petsclib, swarm))
        reserve!(f.buffer, max(n, 1) * sizeof(f.type); spare = 1.05)
    end
    f.on_gpu = true
    write && (f.on_host = false)
    return Ptr{f.type}(f.buffer.p)
end

const GPU_LAYER_PROPERTIES = (:layer_viscosity_factor, :layer_density, :layer_radiogenic_heat, :layer_pre_exponential_factor,
    :layer_power_law_exponent, :layer_activation_energy, :layer_activation_volume, :layer_cohesion_min, :layer_cohesion_max,
    :layer_friction_angle_min, :layer_friction_angle_max, :layer_thermal_conductivity, :eclogite)          # and 7 of the table
"Properties of the layers, one column per layer, and the density tables, one after the other."
function gpu_layer_table(layers)
    r = layers.reactions; tables = Float64[]
    columns = map(eachindex(layers.layer_density)) do l
        t = r === nothing ? nothing : r.layer_table[l]
        eclogite = r === nothing ? layers.layer_density[l] : r.layer_eclogite_density[l]
        properties = Float64[p === :eclogite ? eclogite : getfield(layers, p)[l] for p in GPU_LAYER_PROPERTIES]
        t === nothing && return [properties; -1.0; zeros(6)]
        start = length(tables); append!(tables, vec(t.density_difference))
        [properties; start; t.T0; t.dT; t.P0; t.dP; size(t.density_difference)...]
    end
    return reduce(vcat, columns), tables
end

function ghost_grid(m, da)
    c = Int.(LibPETSc.DMDAGetGhostCorners(petsclib, da))
    m.dimensions == 3 ? GpuGrid(c[1:3], c[4:6]) : GpuGrid((c[1], 0, c[2]), (c[4], 1, c[5]))
end

function gpu_parameters(g::GpuParticles, m, range, layers, da_advection, da_Thermal, dt, move, rk4)
    three = m.dimensions == 3
    table, tables = gpu_layer_table(layers); refined = (m.x_nodes, m.y_nodes, m.z_nodes)
    if !g.has_tables
        upload!(g.tables, tables); foreach((b, v) -> isempty(v) || upload!(b, v), g.nodes, refined)
        g.has_tables = true
    end
    h = (uniform_x(m) ? element_size_x(m) : 0.0, three && uniform_y(m) ? element_size_y(m) : 0.0, uniform_z(m) ? element_size_z(m) : 0.0)
    r = something(layers.reactions, MetamorphicReactions(; layer_table = [], layer_eclogite_density = []))
    return GpuParticleParameters((m.Lx, m.Ly, 0.0), m.domain_depth, m.boundary_offset, h, m.outer_radius,
        (m.reference_viscosity, m.min_viscosity, m.max_viscosity, range.computed_min_viscosity, range.computed_max_viscosity),
        m.constant_rheology_pressure, m.air_layer_thickness, m.temperature_difference, (m.weakening_min, m.weakening_max),
        (m.strain_healing_rate, m.strain_healing_activation_factor, m.strain_healing_reference_temperature), m.shear_heating_scale_factor,
        (m.solidus_reference_temperature, m.solidus_pressure_gradient, m.solidus_depletion_gradient, m.melting_entropy, m.heat_capacity),
        (r.reference_density, r.eclogite_pressure, r.eclogite_temperature, r.eclogite_clapeyron, r.eclogite_pressure_width, r.minimum_temperature),
        dt, map((b, v) -> isempty(v) ? Ptr{Float64}(C_NULL) : Ptr{Float64}(b.p), g.nodes, refined), upload!(g.layers, table), g.tables.p,
        ghost_grid(m, da_advection), ghost_grid(m, da_Thermal), (m.Nx, three ? m.Ny : 1, m.Nz), m.dimensions,
        (m.periodic_boundary, is_annulus(m), m.rheology_model, m.use_nonlinear_method, m.use_plasticity, m.use_viscosity_factor, m.use_pressure_in_rheology,
        m.use_strain_healing, m.use_shear_heating, m.use_viscosity_harmonic_mean, m.use_magmatism, layers.reactions !== nothing, move, rk4))
end

"Calls f; without memory on the GPU, the particles go back to the CPU (false), for the rest of the run."
function try_on_gpu(f, swarm)
    try
        f()
        return true
    catch e
        e isa GpuMemoryError || rethrow()
        swarm_to_host!(swarm)
        GPU_PARTICLES[] === nothing || free!(GPU_PARTICLES[])
        GPU_PARTICLES[] = nothing; PARTICLES_ON_GPU[] = false
        @warn "the particles do not fit in the memory of the GPU: they stay on the CPU"
        return false
    end
end

"""
The loop of update_particles! and update_particles3! on the GPU. `mesh`: local arrays V, T and P, and V0 and V1 with RK4. Returns
nothing if it was not done, or the new `shallowest` and whether there are particles to migrate.
"""
function gpu_update_particles!(m, range, layers, swarm, da_advection, da_Thermal, mesh, dt, move, shallowest)
    PARTICLES_ON_GPU[] || return nothing
    outside, melted = Ref{Clonglong}(0), zeros(3)
    n = Int(LibPETSc.DMSwarmGetLocalSize(petsclib, swarm)); rk4 = length(mesh) == 5
    done = try_on_gpu(swarm) do
        g = gpu_particles(swarm); melt = m.use_magmatism
        # all the memory first: after it, nothing stops the kernel, which changes the fields in place
        on(name; k...) = field_on_gpu!(g, swarm, name; k...)
        coor, layer = on(PIC_COORDINATES), on("layer")
        move && reserve!(g.moved, g.fields[PIC_COORDINATES].buffer.bytes)
        V, T, Pn, stages... = mesh
        foreach((i, a) -> upload!(g.mesh[i], a), (1, 4, 5), (V, T, Pn))
        rk4 && foreach((i, a) -> upload!(g.mesh[i], a), (2, 3), stages)
        parameters = gpu_parameters(g, m, range, layers, da_advection, da_Thermal, dt, move, rk4)
        strain = on("strain_fac"); null = Ptr{Float64}(C_NULL)
        X, Phi = melt ? (on("X"), on("Phi")) : (null, null)
        viscosity, rate = on("geoq_fac"; read = false), on("strain_rate_fac"; read = false)
        dPhi = melt ? on("dPhi"; read = false) : null
        for name in ("strain_fac", "geoq_fac", "strain_rate_fac", (melt ? MELT_FIELDS : ())...); g.fields[name].on_host = false; end
        arrays = GpuParticleArrays(coor, g.moved.p, layer, (viscosity, strain, rate, X, Phi, dPhi), map(b -> b.p, g.mesh), null)
        gpu_check(ccall(dlsym_gpu(:mandyoc_gpu_update_particles), Cint, (Ptr{Cvoid}, Ptr{Cvoid}, Cint, Float64, Ptr{Clonglong}, Ptr{Float64}),
            Ref(parameters), Ref(arrays), n, MELT_TIE_DEPTH, outside, melted), "the update of the particles")
        if move
            f = g.fields[PIC_COORDINATES]
            f.buffer, g.moved = g.moved, f.buffer; f.on_host = false
        end
    end
    done || return nothing
    if melted[3] >= 0
        x, y, z = melted[1], melted[2], -melted[3]
        if m.dimensions == 3
            shallower3(x, y, z, shallowest...) && (shallowest = (x, y, z))
        else
            shallower(x, z, shallowest...) && (shallowest = (x, z))
        end
    end
    return shallowest, move && (outside[] > 0 || MPI.Comm_size(MPI.COMM_WORLD) > 1)
end

"The sums of the particles on the mesh, in the 11 local arrays of particles_to_mesh!; false if they were not done on the GPU."
function gpu_scatter_particles!(m, layers, swarm, da_Thermal, arrays; T = nothing, Pn = nothing)
    PARTICLES_ON_GPU[] || return false
    n = Int(LibPETSc.DMSwarmGetLocalSize(petsclib, swarm)); nodes = length(first(arrays))
    return try_on_gpu(swarm) do
        g = gpu_particles(swarm); melt = m.use_magmatism; null = Ptr{Float64}(C_NULL)
        reserve!(g.sums, 11nodes * sizeof(Float64)); length(g.host_sums) == 11nodes || resize!(g.host_sums, 11nodes)
        layers.reactions === nothing || (upload!(g.mesh[4], T); upload!(g.mesh[5], Pn))
        on(name) = field_on_gpu!(g, swarm, name)
        # dt, the range of viscosity and the mesh of the velocity are not used
        parameters = gpu_parameters(g, m, ViscosityRange(m), layers, da_Thermal, da_Thermal, 0.0, false, false)
        arrays_on_gpu = GpuParticleArrays(on(PIC_COORDINATES), null, on("layer"),
            (on("geoq_fac"), on("strain_fac"), on("strain_rate_fac"), (melt ? map(on, MELT_FIELDS) : (null, null, null))...), map(b -> b.p, g.mesh), g.sums.p)
        gpu_check(ccall(dlsym_gpu(:mandyoc_gpu_scatter_particles), Cint, (Ptr{Cvoid}, Ptr{Cvoid}, Cint, Clonglong, Ptr{Float64}),
            Ref(parameters), Ref(arrays_on_gpu), n, nodes, g.host_sums), "the sums of the particles")
        for (q, a) in enumerate(arrays); copyto!(a, 1, g.host_sums, (q - 1) * nodes + 1, nodes); end
    end
end
