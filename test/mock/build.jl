# Builds the CUDA code of csrc without CUDA (cuda_mock.h):
#   julia --project=. test/mock/build.jl cudss OUTPUT.so      direct solver, with CHOLMOD and UMFPACK in the place of cuDSS (cudss_mock.h;
#                                                             needs a conda PETSc, which comes with SuiteSparse)
#   julia --project=. test/mock/build.jl particles OUTPUT.so  kernels of the particles
using PETSc
part, output = ARGS
prefix = dirname(dirname(PETSc.library_info().path)); csrc = joinpath(@__DIR__, "..", "..", "csrc")
include_dirs = [@__DIR__, joinpath(prefix, "include"), joinpath(prefix, "include", "suitesparse")]
compiler = get(ENV, "CXX", something(Sys.which(joinpath(prefix, "bin", "x86_64-conda-linux-gnu-c++")), "c++"))
sources = part == "cudss" ? ["cudss_solver.cu"] : part == "particles" ? ["gpu_memory.cu", "particles.cu"] : error("cudss or particles?")
libraries = part == "cudss" ? `-L$(joinpath(prefix, "lib")) -lpetsc -lcholmod -lumfpack -Wl,-rpath,$(joinpath(prefix, "lib"))` : ``
run(`$compiler -x c++ -O2 -shared -fPIC -DMANDYOC_CUDA_MOCK $("-I" .* include_dirs) $(joinpath.(csrc, sources)) -o $output $libraries`)
println(output)
