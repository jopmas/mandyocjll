# Builds the shim against the PETSc in use (PETSc_jll or the one in LocalPreferences.toml).
# Usage: julia --project=. csrc/build.jl   (run again after changing PETSc)
using PETSc, MPI
info = PETSc.library_info()
if info.source == :preferences                      # <prefix>/lib/libpetsc*, headers in <prefix>/include
    prefix = dirname(dirname(info.path))
    # a PETSc built from source has the headers of the arch in PETSC_DIR/PETSC_ARCH/include and the others in
    # PETSC_DIR/include; mpi.h is next to the libmpi in use (e.g. a module of the cluster)
    libmpi = MPI.API.libmpi
    mpi_include = isabspath(libmpi) ? joinpath(dirname(dirname(realpath(libmpi))), "include") : ""
    includes = filter(isdir, unique([joinpath(prefix, "include"), joinpath(dirname(prefix), "include"), mpi_include]))
else
    loaded(name) = only(m for (k, m) in Base.loaded_modules if k.name == name)
    includes = [joinpath(loaded("PETSc_jll").artifact_dir, "lib", "petsc", "double_real_Int64", "include"),
        joinpath(loaded("MPICH_jll").artifact_dir, "include")]
end
shim_library = joinpath(@__DIR__, "libmandyoc_shim.$(Sys.isapple() ? "dylib" : "so")")
undefined_flags = Sys.isapple() ? `-undefined dynamic_lookup` : ``
run(`cc -O2 -shared -fPIC $undefined_flags $("-I" .* includes) -o $shim_library $(joinpath(@__DIR__, "cell_dm_shim.c"))`)
println(shim_library)

# CUDA kernels (optional, for -dm_vec_type cuda): only with nvcc and a PETSc built with CUDA. Linked to the shared
# CUDA runtime, the one PETSc uses, so that both share the device memory and the context.
gpu_library = joinpath(@__DIR__, "libmandyoc_gpu.so")
nvcc = Sys.which("nvcc")
petsc_cuda = any(includes) do d
    f = joinpath(d, "petscconf.h"); isfile(f) && occursin("#define PETSC_HAVE_CUDA 1", read(f, String))
end
if !Sys.isapple() && nvcc !== nothing && petsc_cuda
    run(`$nvcc -O3 -shared -Xcompiler -fPIC -cudart shared -o $gpu_library $(joinpath(@__DIR__, "gpu_kernels.cu")) $(joinpath(@__DIR__, "matrix_free.cu")) $("-I" .* includes) -L$(dirname(info.path)) -lpetsc -Xlinker -rpath -Xlinker $(dirname(info.path))`)
    println(gpu_library)
else
    rm(gpu_library; force = true)
    println("no CUDA kernels (", nvcc === nothing ? "nvcc not found" : "PETSc without CUDA", ")")
end
