# julia --project=. test/test_netcdf_output.jl FOLDER
# Writes the same synthetic outputs (2D mesh, velocity, 3D mesh, trajectories, surface) as zarr and as NetCDF-4
# (FOLDER/zarr, FOLDER/nc) for tools/compare_netcdf_zarr.py to compare.
using Mandyocjll
const M = Mandyocjll
dir = isempty(ARGS) ? mktempdir() : ARGS[1]
Nx, Ny, Nz, Lx, Lz, ne = 7, 4, 5, 6.0e5, 1.0e5, 12
function run(format)
    out = joinpath(dir, string(format)); mkpath(out)
    M.OUTPUT_FORMAT[] = format == :nc ? :netcdf : :zarr
    M.OUTPUT_ATTRIBUTES[] = Dict{String, Any}("geometry" => "cartesian")
    w = M.OutputWriter(out; level = 1)
    for step in (0, 5, 10)
        push!(w.times, step * 0.25); push!(w.steps, step)
        t = Float64(step)
        T = [100t + 10x + z for x in 1:Nx, z in 1:Nz]
        M.write_mesh_store(w, "temperature", Nx, Nz, Lx, Lz, [("temperature", Float32, "deg C", T)])
        M.write_mesh_store(w, "velocity", Nx, Nz, Lx, Lz, [("vx", Float64, "m/s", T .* 1e-10), ("vz", Float64, "m/s", -T .* 1e-11)])
        M.write_mesh_store(w, "lithology", Nx, Nz, Lx, Lz, [("lithology", Int8, "ID", Int8.(mod.(T, 5)))])
        m3 = (Nx = Nx, Ny = Ny, Nz = Nz)
        A = [t + x + 10y + 100z for x in 1:Nx, y in 1:Ny, z in 1:Nz]
        M.write_mesh_store3(w, "density", m3, [("density", Float32, "kg/m3", A)]; coordinates = (1.0:Nx, 1.0:Ny, 1.0:Nz))
        x = Float32.(1:Nx); id = M.ZarrArray("id", Int32, ["id"], [ne], Dict{String, Any}("long_name" => "particle_id", "cf_role" => "trajectory_id"))
        var(n, T, a) = M.ZarrArray(n, T, ["time", "id"], [1, ne], Dict{String, Any}("long_name" => n, a...))
        nt = length(w.times); store = joinpath(out, "particles_trajectories.zarr")
        arrays = vcat(M.time_arrays(), [id], [var("x", Float32, ("units" => "m",)), var("lithology", Int8, ())])
        nt == 1 && M.write_chunk(store, id, (0,), 10000 .+ (0:ne-1), 1)
        M.write_chunk(store, arrays[4], (nt - 1, 0), t .+ (1:ne), 1); M.write_chunk(store, arrays[5], (nt - 1, 0), mod.(1:ne, 3), 1)
        M.write_times(w, store)
        M.write_metadata(store, arrays, Dict("time" => [nt], "step" => [nt], "id" => [ne], "x" => [nt, ne], "lithology" => [nt, ne]), 1,
            Dict{String, Any}("Conventions" => "CF-1.8"))
    end
end
run(:zarr); run(:nc)
println("written in ", dir)
