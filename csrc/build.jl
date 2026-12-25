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
    # atomicAdd of doubles (particles.cu) needs sm_60; the default of the nvcc of CUDA 12 is sm_52, and CUDA 13 has no sm_60, but a newer default
    architecture = occursin("compute_60", read(`$nvcc --list-gpu-arch`, String)) ? `-arch=sm_60` : ``
    run(`$nvcc $architecture -O3 -shared -Xcompiler -fPIC -cudart shared -o $gpu_library $(joinpath.(@__DIR__, ["gpu_memory.cu", "gpu_kernels.cu", "matrix_free.cu", "particles.cu"])) $("-I" .* includes) -L$(dirname(info.path)) -lpetsc -Xlinker -rpath -Xlinker $(dirname(info.path))`)
    println(gpu_library)
else
    rm(gpu_library; force = true)
    println("no CUDA kernels (", nvcc === nothing ? "nvcc not found" : "PETSc without CUDA", ")")
end

# Direct solver on the GPU (optional): with cuDSS (1.0 or newer) in CUDSS_DIR, in the conda environment, beside PETSc or in the
# package nvidia-cudss-cu12/13 of pip (CUDSS_DIR = .../site-packages/nvidia/cu12). A library of its own: the others do not need cuDSS.
cudss_solver = joinpath(@__DIR__, "libmandyoc_cudss.so")
rm(cudss_solver; force = true)
if isfile(gpu_library)
    folders = haskey(ENV, "CUDSS_DIR") ? [ENV["CUDSS_DIR"]] : [get(ENV, "CONDA_PREFIX", ""), dirname(dirname(info.path)), "/usr/local", "/usr"]
    found = [(dir, lib) for dir in folders if isfile(joinpath(dir, "include", "cudss.h")) for lib in joinpath.(dir, "lib", ["libcudss.so.1", "libcudss.so"]) if isfile(lib)]
    haskey(ENV, "CUDSS_DIR") && isempty(found) && error("CUDSS_DIR = $(ENV["CUDSS_DIR"]) has no include/cudss.h or no lib/libcudss.so.1")
    if isempty(found)
        println("no direct solver on the GPU (cuDSS not found; see docs/installation.md)")
    else
        dir, lib = first(found)
        run(`$nvcc -O3 -shared -Xcompiler -fPIC -cudart shared -o $cudss_solver $(joinpath(@__DIR__, "cudss_solver.cu")) $("-I" .* includes) -I$(joinpath(dir, "include")) -Xlinker $lib -L$(dirname(info.path)) -lpetsc -Xlinker -rpath -Xlinker $(dirname(info.path)) -Xlinker -rpath -Xlinker $(dirname(lib))`)
        println(cudss_solver)
    end
end
