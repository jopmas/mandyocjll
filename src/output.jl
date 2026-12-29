# Output in zarr (format v2, conventions of xarray), with the same names, dimensions, units and types as
# the .nc files of tapIOca (meshes2netcdf.jl and particles2netcdf.jl): <variable>.zarr instead of <variable>.nc.
# Each step is a new chunk, and the variables are split among the ranks, which write in parallel.
# With OUTPUT_FORMAT[] = :netcdf (netcdf_output = True) every store becomes one NetCDF-4 file (HDF5.jl): same names,
# dimensions, units, types and attributes, chunks of one step with shuffle and deflate. Include after rheology.jl.
using Zlib_jll
using HDF5

# ---- minimal zarr v2 -------------------------------------------------------------
zarr_type(::Type{Float32}) = "<f4"
zarr_type(::Type{Float64}) = "<f8"
zarr_type(::Type{Int8}) = "|i1"
zarr_type(::Type{Int32}) = "<i4"
zarr_type(::Type{Int64}) = "<i8"
json(x::AbstractString) = "\"" * replace(x, "\\" => "\\\\", "\"" => "\\\"") * "\""
json(x::Real) = string(x)
json(x::Nothing) = "null"
json(x::Union{Tuple, AbstractVector}) = "[" * join(json.(x), ", ") * "]"
json(x::AbstractDict) = "{" * join((json(string(k)) * ": " * json(x[k]) for k in sort(collect(keys(x)))), ", ") * "}"

function write_atomic(path, data)        # a reader never sees a partially written file during the simulation
    mkpath(dirname(path)); tmp = path * ".tmp"
    write(tmp, data); mv(tmp, path; force = true)
end

"z_stream of zlib.h."
mutable struct ZStream
    next_in::Ptr{UInt8}; avail_in::Cuint; total_in::Culong
    next_out::Ptr{UInt8}; avail_out::Cuint; total_out::Culong
    msg::Ptr{UInt8}; state::Ptr{Cvoid}; zalloc::Ptr{Cvoid}; zfree::Ptr{Cvoid}; opaque::Ptr{Cvoid}
    data_type::Cint; adler::Culong; reserved::Culong
    ZStream() = new(C_NULL, 0, 0, C_NULL, 0, 0, C_NULL, C_NULL, C_NULL, C_NULL, C_NULL, 0, 0, 0)
end

const ZLIB_BLOCK = 2^20                  # bytes compressed by each task

"Raw deflate of n bytes at `data`: a piece of a stream that ends at a byte, or its end (`last`)."
function deflate_block(data::Ptr{UInt8}, n, level, last)
    z = ZStream()
    # raw deflate (-15 window bits), 8: the memory level of compress2
    r = @ccall libz.deflateInit2_(z::Ref{ZStream}, level::Cint, 8::Cint, (-15)::Cint, 8::Cint, 0::Cint, "1"::Cstring, sizeof(ZStream)::Cint)::Cint
    r == 0 || error("deflateInit2: $r")
    # deflateBound does not count the empty block of the flush (up to 6 bytes)
    out = Vector{UInt8}(undef, @ccall(libz.deflateBound(z::Ref{ZStream}, n::Culong)::Culong) + 16)
    GC.@preserve out begin
        z.next_in, z.avail_in, z.next_out, z.avail_out = data, n, pointer(out), length(out)
        r = @ccall libz.deflate(z::Ref{ZStream}, (last ? 4 : 2)::Cint)::Cint           # Z_FINISH or Z_SYNC_FLUSH
    end
    done = z.avail_in == 0 && z.avail_out > 0 && r == (last ? 1 : 0); written = Int(z.total_out)
    @ccall libz.deflateEnd(z::Ref{ZStream})::Cint
    done || error("deflate: $r")
    return resize!(out, written)
end

"""
zlib stream of the bytes of `data`. With threads, large arrays are split in blocks compressed at the same time and joined in one
stream (as pigz does), which any zlib reads; the 1-process runs on the GPU write all the particles alone.
"""
function zlib_compress(data::Array, level)
    n = sizeof(data)
    if Threads.nthreads() == 1 || n <= ZLIB_BLOCK
        out = Vector{UInt8}(undef, ccall((:compressBound, libz), Culong, (Culong,), n))
        size = Ref{Culong}(length(out))
        r = ccall((:compress2, libz), Cint, (Ptr{UInt8}, Ptr{Culong}, Ptr{Cvoid}, Culong, Cint), out, size, data, n, level)
        r == 0 || error("compress2: $r")
        return resize!(out, size[])
    end
    nb = cld(n, ZLIB_BLOCK); parts = Vector{Vector{UInt8}}(undef, nb); sums = Vector{Culong}(undef, nb)
    bytes(b) = min(ZLIB_BLOCK, n - (b - 1) * ZLIB_BLOCK)
    GC.@preserve data Threads.@threads :dynamic for b in 1:nb
        p = Ptr{UInt8}(pointer(data)) + (b - 1) * ZLIB_BLOCK
        parts[b] = deflate_block(p, bytes(b), level, b == nb)
        sums[b] = @ccall libz.adler32(1::Culong, p::Ptr{UInt8}, bytes(b)::Cuint)::Culong
    end
    adler = sums[1]
    for b in 2:nb
        adler = @ccall libz.adler32_combine(adler::Culong, sums[b]::Culong, bytes(b)::Clong)::Culong
    end
    # header (deflate, 32 KB window), the blocks and the Adler-32 of all the data
    return vcat(UInt8[0x78, 0x01], parts..., reinterpret(UInt8, [hton(UInt32(adler))]))
end

struct ZarrArray
    name::String
    type::DataType
    dims::Vector{String}                 # order of xarray (C), time first
    chunks::Vector{Int}
    attributes::Dict{String, Any}
end
zarray_json(a::ZarrArray, shape, level) = json(Dict("zarr_format" => 2, "shape" => shape, "chunks" => a.chunks, "dtype" => zarr_type(a.type),
    "compressor" => Dict("id" => "zlib", "level" => level), "fill_value" => nothing,     # xarray masks a fill_value of zarr v2
    "order" => "C", "filters" => nothing))
zattrs_json(a::ZarrArray) = json(merge(a.attributes, Dict{String, Any}("_ARRAY_DIMENSIONS" => a.dims)))

"Output format: :zarr (one <variable>.zarr per variable) or :netcdf (one <variable>.nc, `netcdf_output = True`)."
const OUTPUT_FORMAT = Ref(:zarr)

"""
Writes a chunk; in C order the last index varies fastest, so `data` has x first (order of Julia).
With the NetCDF format the chunks are only kept: `write_metadata`, called at the end of every store, writes them.
"""
function write_chunk(store, a::ZarrArray, index, data, level)
    OUTPUT_FORMAT[] == :netcdf && return netcdf_keep!(store, a, index, data)
    write_atomic(joinpath(store, a.name, join(index, ".")),
        zlib_compress(convert(Array{a.type}, data), level))
end

"Global attributes of every store (run_scenario): the geometry of the domain."
const OUTPUT_ATTRIBUTES = Ref(Dict{String, Any}())
"""
Attributes of the geometry. In the annulus the mesh variables keep the logical coordinates (x: arc length at the outer
radius, z: radius - outer radius) and vx, vz are the tangential and radial velocities; the physical position is
X = r sin(theta), Z = r cos(theta) - outer_radius, with r = outer_radius + z and theta = (x - lx/2)/outer_radius.
"""
geometry_attributes(m::ModelParameters) = is_annulus(m) ?
    Dict{String, Any}("geometry" => "annulus", "outer_radius" => m.outer_radius, "inner_radius" => inner_radius(m),
        "angular_span_degrees" => rad2deg(angular_span(m)), "lx" => m.Lx,
        "velocity_components" => "vx: tangential (increasing x, clockwise), vz: radial (outward)") :
    Dict{String, Any}("geometry" => "cartesian")

"Metadata of the store (.zgroup, .zarray, .zattrs and the consolidated .zmetadata)."
function write_metadata(store, arrays, shapes, level, attributes = OUTPUT_ATTRIBUTES[])
    OUTPUT_FORMAT[] == :netcdf && return netcdf_flush!(store, arrays, shapes, level, attributes)
    meta = Dict(".zgroup" => "{\"zarr_format\": 2}", ".zattrs" => json(attributes))
    for a in arrays
        meta["$(a.name)/.zarray"] = zarray_json(a, shapes[a.name], level)
        meta["$(a.name)/.zattrs"] = zattrs_json(a)
    end
    for (k, v) in meta; write_atomic(joinpath(store, k), v); end
    write_atomic(joinpath(store, ".zmetadata"),
        "{\"zarr_consolidated_format\": 1, \"metadata\": {" * join((json(k) * ": " * meta[k] for k in sort(collect(keys(meta)))), ", ") * "}}")
end

# ---- NetCDF-4 (HDF5) backend of the stores ------------------------------------------
# Each <variable>.zarr becomes <variable>.nc with the same arrays: write_chunk keeps the chunks of a store and
# write_metadata (the last call of each store) appends them to the file. Julia order is the reverse of the file order:
# an array (x, z) with the step as last index is the (time, z, x) of xarray. Dimension scales as the files of tapIOca.
const NETCDF_PENDING = Dict{String, Dict{String, Vector{Tuple{Any, Any}}}}()

netcdf_path(store) = replace(store, r"\.zarr$" => ".nc")
netcdf_type(a::ZarrArray) = a.name == "time" ? Float64 : a.type      # time in float64, as in the .nc of tapIOca

function netcdf_keep!(store, a::ZarrArray, index, data)
    chunks = get!(Dict{String, Vector{Tuple{Any, Any}}}, NETCDF_PENDING, store)
    push!(get!(Vector{Tuple{Any, Any}}, chunks, a.name), (index, convert(Array{netcdf_type(a)}, data)))
    return nothing
end

"The 1-D array `name` of the pending chunks (the chunks in order of their index), first `n` values."
function netcdf_vector(pending, name, n)
    chunks = sort(pending[name]; by = c -> c[1][1])
    return vcat((vec(c[2]) for c in chunks)...)[1:n]
end

function netcdf_create(file, arrays, shapes, level, attributes, pending)
    fid = h5open(file, "w"; track_order = true)
    for (k, v) in attributes; attrs(fid)[k] = v; end
    scales = Dict{String, HDF5.Dataset}()
    for a in arrays
        if a.dims == [a.name]                                  # coordinate (time: unlimited)
            n = shapes[a.name][1]; unlimited = a.name == "time"
            ds = create_dataset(fid, a.name, datatype(netcdf_type(a)), dataspace((n,); max_dims = unlimited ? (-1,) : (n,));
                chunk = (unlimited ? TIME_CHUNK : max(n, 1),))
            n > 0 && (ds[:] = netcdf_vector(pending, a.name, n))
            HDF5.API.h5ds_set_scale(ds, a.name)
            scales[a.name] = ds
        elseif a.name == "step"
            ds = create_dataset(fid, "step", datatype(Int32), dataspace((0,); max_dims = (-1,)); chunk = (TIME_CHUNK,))
            HDF5.API.h5ds_attach_scale(ds, scales["time"], 0)
        else                                                    # variable (time, dims...), one chunk per step
            inner = Tuple(shapes[a.name][2:end]); order = reverse(inner)
            ds = create_dataset(fid, a.name, datatype(a.type), dataspace((order..., 0); max_dims = (order..., -1));
                chunk = (order..., 1), shuffle = true, deflate = level, fill_time = :never)
            for (i, d) in enumerate(a.dims)                    # C index of the dimension = position in dims - 1
                HDF5.API.h5ds_attach_scale(ds, scales[d], i - 1)
            end
        end
        for (k, v) in a.attributes; attrs(fid[a.name])[k] = v; end
    end
    return fid
end

function netcdf_flush!(store, arrays, shapes, level, attributes)
    pending = pop!(NETCDF_PENDING, store); file = netcdf_path(store); nt = shapes["time"][1]
    fid = isfile(file) ? h5open(file, "r+"; track_order = true) : netcdf_create(file, arrays, shapes, level, attributes, pending)
    try
        for name in ("time", "step")
            ds = fid[name]
            size(ds, 1) == nt || HDF5.set_extent_dims(ds, (nt,))
            ds[1:nt] = netcdf_vector(pending, name, nt)
        end
        for a in arrays
            (a.dims == [a.name] || a.name == "step") && continue
            ds = fid[a.name]; data = pending[a.name][end][2]
            HDF5.set_extent_dims(ds, (size(ds)[1:end-1]..., nt))
            ds[(Colon() for _ in 1:ndims(ds)-1)..., nt] = data
        end
    finally
        close(fid)
    end
end

# ---- variables of Mandyoc --------------------------------------------------------
# name => (type, unit), as in meshes2netcdf.jl
const OUTPUT_VARIABLES = ["density" => (Float32, "kg/m3"), "viscosity" => (Float64, "Pa.s"), "pressure" => (Float32, "Pa"),
    "strain" => (Float64, "dimensionless"), "strain_rate" => (Float64, "1/s"), "temperature" => (Float32, "deg C"),
    "velocity" => (Float64, "m/s"), "heat" => (Float64, "W/kg"), "thermal_diffusivity" => (Float64, "m2/s"),
    "Phi" => (Float64, "dimensionless"), "dPhi" => (Float64, "dimensionless"), "X_depletion" => (Float64, "dimensionless")]
const MELT_OUTPUTS = ("Phi", "dPhi", "X_depletion")    # written with the magmatism
const TIME_CHUNK = 1024                  # time and step are in a single chunk, rewritten at each output

mutable struct OutputWriter
    path::String
    level::Int                           # zlib level (0 to 9)
    variables::Vector{String}
    export_lithology::Bool               # export_lithology
    write_particles::Bool                # print_step_files
    times::Vector{Float64}               # Myr
    steps::Vector{Int}
    seconds::Float64                     # time spent writing
end
function OutputWriter(path; level = 1, export_thermal_diffusivity = false, export_lithology = false, write_particles = false,
    magmatism = false)
    names = [k for (k, _) in OUTPUT_VARIABLES if (k != "thermal_diffusivity" || export_thermal_diffusivity) && (magmatism || !(k in MELT_OUTPUTS))]
    return OutputWriter(path, level, names, export_lithology, write_particles, Float64[], Int[], 0.0)
end

"Stops if the folder already has the output of a previous run."
function check_output_folder(path)
    names = vcat(first.(OUTPUT_VARIABLES), ["lithology", "particles_trajectories", "surface"])
    stale = vcat([joinpath(path, "$v.zarr") for v in names], [joinpath(path, "$v.nc") for v in names])
    any(ispath, stale) && error("there are already zarr or NetCDF outputs in $path; move or delete them before running again")
end

"Gathers a field of the DMDA on rank `root` (natural order, x first)."
function gather_field(vec, da, dof, Nx, Nz, root)
    comm = MPI.COMM_WORLD
    corners = MPI.Gather(Int32[Int32(c) for c in LibPETSc.DMDAGetCorners(P, da)[[1, 2, 4, 5]]], comm; root)
    values = PETSc.with_local_array!(copy, vec; write = false)
    MPI.Comm_rank(comm) == root || (MPI.Gatherv!(values, nothing, comm; root); return nothing)
    c = reshape(corners, 4, :); counts = [Int32(dof * c[3, r] * c[4, r]) for r in axes(c, 2)]
    buffer = zeros(sum(counts)); MPI.Gatherv!(values, VBuffer(buffer, counts), comm; root)
    out = zeros(dof, Nx, Nz); o = 0
    for r in axes(c, 2)
        n = counts[r]; block = reshape(view(buffer, o+1:o+n), dof, Int(c[3, r]), Int(c[4, r])); o += n
        out[:, c[1, r]+1:c[1, r]+c[3, r], c[2, r]+1:c[2, r]+c[4, r]] .= block
    end
    return out
end

time_arrays() = [ZarrArray("time", Float32, ["time"], [TIME_CHUNK], Dict{String, Any}("units" => "Myr", "long_name" => "time", "axis" => "T")),
    ZarrArray("step", Int32, ["time"], [TIME_CHUNK], Dict{String, Any}("units" => "", "long_name" => "step"))]
axis_array(name, n) = ZarrArray(name, Float32, [name], [n], Dict{String, Any}("units" => "m", "long_name" => name, "axis" => uppercase(name)))

function write_times(w, store)
    t, s = time_arrays()
    for c in 0:(length(w.times)-1)÷TIME_CHUNK
        r = c*TIME_CHUNK+1:min((c + 1) * TIME_CHUNK, length(w.times))
        pad(v) = vcat(v[r], zeros(eltype(v), TIME_CHUNK - length(r)))
        write_chunk(store, t, (c,), pad(w.times), w.level); write_chunk(store, s, (c,), pad(w.steps), w.level)
    end
end

# regular mesh: one chunk per step; `fields` = [(name, type, unit, matrix [x, z])]
function write_mesh_store(w, variable, Nx, Nz, Lx, Lz, fields; xs = range(0, Lx, length = Nx), zs = range(-Lz, 0, length = Nz))
    store = joinpath(w.path, "$variable.zarr"); nt = length(w.times)
    x, z = axis_array("x", Nx), axis_array("z", Nz)
    arrays = vcat(time_arrays(), [x, z], [ZarrArray(n, T, ["time", "z", "x"], [1, Nz, Nx],
        Dict{String, Any}("long_name" => n, "units" => u)) for (n, T, u, _) in fields])
    if nt == 1
        write_chunk(store, x, (0,), xs, w.level); write_chunk(store, z, (0,), zs, w.level)
    end
    for (a, (_, _, _, data)) in zip(arrays[5:end], fields); write_chunk(store, a, (nt - 1, 0, 0), data, w.level); end
    write_times(w, store)
    shapes = Dict{String, Vector{Int}}("time" => [nt], "step" => [nt], "x" => [Nx], "z" => [Nz])
    for (n, _, _, _) in fields; shapes[n] = [nt, Nz, Nx]; end
    write_metadata(store, arrays, shapes, w.level)
end

"Gathers a field of the 3D DMDA on rank `root` (natural order, x first): [dof, x, y, z]."
function gather_field3(vec, da, dof, Nx, Ny, Nz, root)
    comm = MPI.COMM_WORLD
    corners = MPI.Gather(Int32[Int32(c) for c in LibPETSc.DMDAGetCorners(P, da)], comm; root)
    values = PETSc.with_local_array!(copy, vec; write = false)
    MPI.Comm_rank(comm) == root || (MPI.Gatherv!(values, nothing, comm; root); return nothing)
    c = reshape(corners, 6, :); counts = [Int32(dof * c[4, r] * c[5, r] * c[6, r]) for r in axes(c, 2)]
    buffer = zeros(sum(counts)); MPI.Gatherv!(values, VBuffer(buffer, counts), comm; root)
    out = zeros(dof, Nx, Ny, Nz); o = 0
    for r in axes(c, 2)
        n = counts[r]; block = reshape(view(buffer, o+1:o+n), dof, Int(c[4, r]), Int(c[5, r]), Int(c[6, r])); o += n
        out[:, c[1, r]+1:c[1, r]+c[4, r], c[2, r]+1:c[2, r]+c[5, r], c[3, r]+1:c[3, r]+c[6, r]] .= block
    end
    return out
end

# regular 3D mesh: one chunk per step, dims (time, z, y, x); `fields` = [(name, type, unit, array [x, y, z])]
function write_mesh_store3(w, variable, m, fields; sizes = (m.Nx, m.Ny, m.Nz),
    coordinates = (x_coordinates(m), y_coordinates(m), z_coordinates(m)))
    store = joinpath(w.path, "$variable.zarr"); nt = length(w.times); Nx, Ny, Nz = sizes
    x, y, z = axis_array("x", Nx), axis_array("y", Ny), axis_array("z", Nz)
    arrays = vcat(time_arrays(), [x, y, z], [ZarrArray(n, T, ["time", "z", "y", "x"], [1, Nz, Ny, Nx],
        Dict{String, Any}("long_name" => n, "units" => u)) for (n, T, u, _) in fields])
    if nt == 1
        write_chunk(store, x, (0,), coordinates[1], w.level); write_chunk(store, y, (0,), coordinates[2], w.level)
        write_chunk(store, z, (0,), coordinates[3], w.level)
    end
    for (a, (_, _, _, data)) in zip(arrays[6:end], fields); write_chunk(store, a, (nt - 1, 0, 0, 0), data, w.level); end
    write_times(w, store)
    shapes = Dict{String, Vector{Int}}("time" => [nt], "step" => [nt], "x" => [Nx], "y" => [Ny], "z" => [Nz])
    for (n, _, _, _) in fields; shapes[n] = [nt, Nz, Ny, Nx]; end
    write_metadata(store, arrays, shapes, w.level)
end

"Cell of a point in a mesh with each element split in r: r * element + the cell inside it (0 to r - 1)."
fine_index(element, fraction, r) = r * element + clamp(trunc(Int, fraction * r), 0, r - 1)
"Nodes of the mesh with each element split in r, along :x, :y or :z (as the lithology)."
function fine_coordinates(m, axis, r)
    nodes = axis == :x ? collect(x_coordinates(m)) : axis == :y ? collect(y_coordinates(m)) : collect(z_coordinates(m))
    axis == :x && uniform_x(m) && return range(0, m.Lx, length = r * (m.Nx - 1) + 1)
    axis == :y && uniform_y(m) && return range(0, m.Ly, length = r * (m.Ny - 1) + 1)
    axis == :z && uniform_z(m) && return range(-m.domain_depth, 0, length = r * (m.Nz - 1) + 1)
    return vcat([nodes[e] + q * (nodes[e+1] - nodes[e]) / r for e in 1:length(nodes)-1 for q in 0:r-1], nodes[end])
end

"Lithology on a 5 times finer mesh, as tapIOca does with the litho_* files."
function lithology_mesh(m, particle_swarm, root)
    n, k = 5(m.Nx - 1) + 1, 5(m.Nz - 1) + 1
    local_mesh = fill(Int8(-1), n, k)
    with_field(particle_swarm, PIC_COORDINATES, Float64; write = false) do c
        with_field(particle_swarm, "layer", PInt; write = false) do layer
            for p in eachindex(layer)
                if uniform_x(m) && uniform_z(m)
                    i = trunc(Int, c[2p-1] * 5 / element_size_x(m)); j = trunc(Int, -c[2p] * 5 / element_size_z(m))
                    0 <= i < n && 0 <= j < k && (local_mesh[i+1, k-j] = layer[p])
                else                     # each element split in 5 x 5 cells; the cell goes to its upper node, as above
                    i, j = fine_index(locate_x(m, c[2p-1])..., 5), fine_index(locate_z(m, c[2p])..., 5)
                    local_mesh[i+1, min(j + 2, k)] = layer[p]
                end
            end
        end
    end
    mesh = MPI.Reduce(local_mesh, max, MPI.COMM_WORLD; root)
    mesh === nothing && return nothing
    return fill_empty_cells!(mesh)
end

"""
Cells without particles (-1) get the layer of a neighbor, repeated until all are filled. The neighbors are tried
in the order of the 2D code: above, below, left, right (and, in 3D, then front and back).
"""
function fill_empty_cells!(mesh)
    N = ndims(mesh)
    steps = N == 2 ? (CartesianIndex(0, 1), CartesianIndex(0, -1), CartesianIndex(-1, 0), CartesianIndex(1, 0)) :
        (CartesianIndex(0, 0, 1), CartesianIndex(0, 0, -1), CartesianIndex(-1, 0, 0), CartesianIndex(1, 0, 0),
         CartesianIndex(0, -1, 0), CartesianIndex(0, 1, 0))
    inside = CartesianIndices(mesh)
    while any(<(0), mesh)
        old = copy(mesh); changed = false
        for c in inside
            old[c] < 0 || continue
            for d in steps
                a = c + d
                if a in inside && old[a] >= 0
                    mesh[c] = old[a]; changed = true
                    break
                end
            end
        end
        changed || break
    end
    return mesh
end

"""
Lithology in 3D on a mesh `LITHOLOGY_REFINEMENT_3D` times finer than the elements in each direction (5 in 2D; less
in 3D to keep the memory and the files small): dimensions [x, y, z].
"""
const LITHOLOGY_REFINEMENT_3D = 2
function lithology_mesh3(m, particle_swarm, root)
    r = LITHOLOGY_REFINEMENT_3D
    n, q, k = r * (m.Nx - 1) + 1, r * (m.Ny - 1) + 1, r * (m.Nz - 1) + 1
    local_mesh = fill(Int8(-1), n, q, k)
    with_field(particle_swarm, PIC_COORDINATES, Float64; write = false) do c
        with_field(particle_swarm, "layer", PInt; write = false) do layer
            for p in eachindex(layer)
                if uniform_mesh(m)
                    i = trunc(Int, c[3p-2] * r / element_size_x(m)); j = trunc(Int, c[3p-1] * r / element_size_y(m))
                    l = trunc(Int, -c[3p] * r / element_size_z(m))
                    0 <= i < n && 0 <= j < q && 0 <= l < k && (local_mesh[i+1, j+1, k-l] = layer[p])
                else
                    i, j = fine_index(locate_x(m, c[3p-2])..., r), fine_index(locate_y(m, c[3p-1])..., r)
                    l = fine_index(locate_z(m, c[3p])..., r)
                    local_mesh[i+1, j+1, min(l + 2, k)] = layer[p]
                end
            end
        end
    end
    mesh = MPI.Reduce(local_mesh, max, MPI.COMM_WORLD; root)
    mesh === nothing && return nothing
    return fill_empty_cells!(mesh)
end

"""
Trajectories of the first particle of each element (those the C++ code writes to step_*); in 3D with y, and the
id is the element (x first, then y, then z), as in 2D.
"""
function write_trajectories(w, m, particle_swarm, root)
    comm = MPI.COMM_WORLD; ppe = particles_per_element(m); three = m.dimensions == 3; d = three ? 3 : 2
    tag = with_field(copy, particle_swarm, "itag", PInt; write = false); coor = with_field(copy, particle_swarm, PIC_COORDINATES, Float64; write = false)
    layer = with_field(copy, particle_swarm, "layer", PInt; write = false); strain = with_field(copy, particle_swarm, "strain_fac", Float64; write = false)
    keep = findall(t -> t > 0 && (t - 1) % ppe == 0, tag)
    nv = d + 3                           # element, coordinates, layer, strain
    local_values = zeros(nv, length(keep))
    for (n, p) in enumerate(keep)
        local_values[1, n] = (tag[p] - 1) ÷ ppe
        for c in 1:d; local_values[1+c, n] = coor[d*(p-1)+c]; end
        local_values[d+2, n] = layer[p]; local_values[d+3, n] = strain[p]
    end
    counts = MPI.Gather(Int32(length(local_values)), comm; root)
    MPI.Comm_rank(comm) == root || (MPI.Gatherv!(local_values, nothing, comm; root); return)
    all_values = zeros(nv, sum(counts) ÷ nv); MPI.Gatherv!(local_values, VBuffer(all_values, counts), comm; root)
    ne = (m.Nx - 1) * (m.Nz - 1) * (three ? m.Ny - 1 : 1); nt = length(w.times); store = joinpath(w.path, "particles_trajectories.zarr")
    xyz = [fill(-999.0, ne) for _ in 1:d]; l, s = fill(-1, ne), fill(-999.0, ne)   # removed particles, as in particles2netcdf.jl
    for c in eachcol(all_values)
        i = Int(c[1]) + 1
        for q in 1:d; xyz[q][i] = c[1+q]; end
        l[i] = Int(c[d+2]); s[i] = c[d+3]
    end
    variable(n, T, a) = ZarrArray(n, T, ["time", "id"], [1, ne], Dict{String, Any}("long_name" => n, a...))
    id = ZarrArray("id", Int32, ["id"], [ne], Dict{String, Any}("long_name" => "particle_id", "cf_role" => "trajectory_id"))
    names = three ? ("x", "y", "z") : ("x", "z")
    coords = [variable(n, Float32, ("units" => "m", "axis" => uppercase(n))) for n in names]
    arrays = vcat(time_arrays(), [id], coords, [variable("lithology", Int8, ("coordinates" => "time " * join(reverse(names), " "),)),
        variable("strain", Float32, ("units" => "dimensionless",))])
    nt == 1 && write_chunk(store, id, (0,), 10000 .+ (0:ne-1), w.level)
    for (a, data) in zip(arrays[4:end], (xyz..., l, s)); write_chunk(store, a, (nt - 1, 0), data, w.level); end
    write_times(w, store)
    shapes = Dict{String, Vector{Int}}("time" => [nt], "step" => [nt], "id" => [ne])
    for a in arrays[4:end]; shapes[a.name] = [nt, ne]; end
    write_metadata(store, arrays, shapes, w.level, Dict{String, Any}("Conventions" => "CF-1.8", "featureType" => "trajectory",
        "description" => "particle trajectories", "reference_timestep" => "0"))
end

"Surface (surface.zarr): the height of the regular points, as surface.nc of tapIOca (x from 0 to Lx)."
function write_surface_store(w, surface, Lx)
    store = joinpath(w.path, "surface.zarr"); nt = length(w.times); n = length(surface.z)
    x = axis_array("x", n)
    height = ZarrArray("surface", Float32, ["time", "x"], [1, n], Dict{String, Any}("long_name" => "surface", "units" => "m"))
    arrays = vcat(time_arrays(), [x, height])
    nt == 1 && write_chunk(store, x, (0,), range(0, Lx, length = n), w.level)
    write_chunk(store, height, (nt - 1, 0), surface.z, w.level)
    write_times(w, store)
    write_metadata(store, arrays, Dict{String, Vector{Int}}("time" => [nt], "step" => [nt], "x" => [n], "surface" => [nt, n]), w.level)
end

"Surface in 3D (surface.zarr): the height of the regular points, dimensions (time, y, x)."
function write_surface_store(w, surface::Surface3D, Lx)
    store = joinpath(w.path, "surface.zarr"); nt = length(w.times); nx, ny = size(surface.z)
    x, y = axis_array("x", nx), axis_array("y", ny)
    height = ZarrArray("surface", Float32, ["time", "y", "x"], [1, ny, nx], Dict{String, Any}("long_name" => "surface", "units" => "m"))
    arrays = vcat(time_arrays(), [x, y, height])
    if nt == 1
        write_chunk(store, x, (0,), surface.x, w.level); write_chunk(store, y, (0,), surface.y, w.level)
    end
    write_chunk(store, height, (nt - 1, 0, 0), surface.z, w.level)
    write_times(w, store)
    write_metadata(store, arrays, Dict{String, Vector{Int}}("time" => [nt], "step" => [nt], "x" => [nx], "y" => [ny], "surface" => [nt, ny, nx]), w.level)
end

"Appends the current state of the model to the zarr stores."
function write_output!(w::OutputWriter, s::Model, step; surface = nothing)
    start = MPI.Wtime(); comm = MPI.COMM_WORLD; m = s.m; rank, np = MPI.Comm_rank(comm), MPI.Comm_size(comm)
    push!(w.times, s.time / SECONDS_PER_YEAR / 1e6); push!(w.steps, step)
    MPI.Barrier(comm)
    f = s.fields
    sources = Dict("density" => (f.density_field, s.da_Thermal, 1), "viscosity" => (f.viscosity_factor, s.da_Thermal, 1),
        "pressure" => (s.pressure_thermal_mesh, s.da_Thermal, 1), "strain" => (f.strain_field, s.da_Thermal, 1),
        "strain_rate" => (f.strain_rate_field, s.da_Thermal, 1), "temperature" => (s.temperature, s.da_Thermal, 1),
        "velocity" => (s.velocity_next, s.da_Veloc, 2), "heat" => (f.radiogenic_heat_field, s.da_Thermal, 1),
        "thermal_diffusivity" => (f.thermal_diffusivity_field, s.da_Thermal, 1), "Phi" => (f.melt_fraction_field, s.da_Thermal, 1),
        "dPhi" => (f.melt_increment_field, s.da_Thermal, 1), "X_depletion" => (f.depletion_field, s.da_Thermal, 1))
    info = Dict(OUTPUT_VARIABLES)
    if m.dimensions == 3
        for (n, name) in enumerate(w.variables)
            vec, da, dof = sources[name]; root = (n - 1) % np; T, u = info[name]
            dof = name == "velocity" ? 3 : dof
            a = gather_field3(vec, da, dof, m.Nx, m.Ny, m.Nz, root)
            a === nothing && continue
            a[abs.(a) .< 1e-50] .= 0
            fields = dof == 3 ? [("vx", T, u, a[1, :, :, :]), ("vy", T, u, a[2, :, :, :]), ("vz", T, u, a[3, :, :, :])] :
                [(name, T, u, a[1, :, :, :])]
            write_mesh_store3(w, name, m, fields)
        end
        if w.export_lithology
            root = length(w.variables) % np; mesh = lithology_mesh3(m, s.particle_swarm, root)
            mesh === nothing || write_mesh_store3(w, "lithology", m, [("lithology", Int8, "ID", mesh)]; sizes = size(mesh),
                coordinates = Tuple(fine_coordinates(m, a, LITHOLOGY_REFINEMENT_3D) for a in (:x, :y, :z)))
        end
        w.write_particles && write_trajectories(w, m, s.particle_swarm, (length(w.variables) + 1) % np)
        surface !== nothing && rank == length(w.variables) % np && write_surface_store(w, surface, m.Lx)
        MPI.Barrier(comm); w.seconds += MPI.Wtime() - start
        return
    end
    for (n, name) in enumerate(w.variables)                          # each variable is written by one rank
        vec, da, dof = sources[name]; root = (n - 1) % np; T, u = info[name]
        a = gather_field(vec, da, dof, m.Nx, m.Nz, root)
        a === nothing && continue
        a[abs.(a) .< 1e-50] .= 0
        fields = dof == 2 ? [("vx", T, u, a[1, :, :]), ("vz", T, u, a[2, :, :])] : [(name, T, u, a[1, :, :])]
        write_mesh_store(w, name, m.Nx, m.Nz, m.Lx, m.domain_depth, fields; xs = x_coordinates(m), zs = z_coordinates(m))
    end
    if w.export_lithology
        root = length(w.variables) % np; mesh = lithology_mesh(m, s.particle_swarm, root)
        mesh === nothing || write_mesh_store(w, "lithology", size(mesh)..., m.Lx, m.domain_depth, [("lithology", Int8, "ID", mesh)];
            xs = fine_coordinates(m, :x, 5), zs = fine_coordinates(m, :z, 5))
    end
    w.write_particles && write_trajectories(w, m, s.particle_swarm, (length(w.variables) + 1) % np)
    surface !== nothing && rank == (length(w.variables) + 2) % np && write_surface_store(w, surface, m.Lx)
    MPI.Barrier(comm)
    w.seconds += MPI.Wtime() - start
end
