# Builds the direct solver of csrc/cudss_solver.cu without CUDA, with CHOLMOD and UMFPACK in the place of cuDSS:
#   julia --project=. test/mock/build.jl OUTPUT.so        (needs a conda PETSc, which comes with SuiteSparse)
using PETSc
prefix = dirname(dirname(PETSc.library_info().path)); root = joinpath(@__DIR__, "..", "..")
include_dirs = [@__DIR__, joinpath(prefix, "include"), joinpath(prefix, "include", "suitesparse")]
compiler = get(ENV, "CXX", something(Sys.which(joinpath(prefix, "bin", "x86_64-conda-linux-gnu-c++")), "c++"))
run(`$compiler -x c++ -O2 -shared -fPIC -DMANDYOC_CUDSS_MOCK $("-I" .* include_dirs) $(joinpath(root, "csrc", "cudss_solver.cu")) -o $(ARGS[1]) -L$(joinpath(prefix, "lib")) -lpetsc -lcholmod -lumfpack -Wl,-rpath,$(joinpath(prefix, "lib"))`)
println(ARGS[1])
