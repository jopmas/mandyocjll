# julia --project=. test/test_matrix_free_default.jl   (no GPU needed; 1 rank)
# When the velocity matrix is matrix-free by default, and when the run goes on storing it (choose_matrix_free!)
include("../src/particle_swarm.jl"); include("../src/thermal.jl"); include("../src/thermal3d.jl")
include("../src/stokes.jl"); include("../src/stokes3d.jl")

report(ok, text) = println("RESULT ", ok ? "OK   " : "FAIL ", text)

function main()
    PETSc.initialize(P; options = ["-mat_type", "aijcusparse", "-veloc_pc_type", "gamg", "-matptap_backend_cpu", "0"])
    model(; o...) = ModelParameters(; dimensions = 3, Nx = 5, Ny = 5, Nz = 5, Lx = 1e5, Ly = 1e5, domain_depth = 1e5, o...)
    m, said = model(), String[]
    choose(m, ranks, request) = (empty!(said); choose_matrix_free!(m, ranks, request, (t...) -> push!(said, string(t...))); MATRIX_FREE[])
    fails(m, ranks, request) = try choose(m, ranks, request); false; catch e; e isa ErrorException; end
    report(!choose(m, 1, nothing) && isempty(said) && fails(m, 1, true), "CPU vectors: nothing changes, and -matrix_free stops")
    DM_VEC_TYPE[] = "cuda"
    report(!choose(ModelParameters(), 1, nothing) && isempty(said), "2D: nothing changes")
    built = matrix_free_obstacle(m, 1) === nothing                   # false without the CUDA library
    report(built || occursin("make", matrix_free_obstacle(m, 1)), "3D, 1 rank, GAMG: " * (built ? "matrix-free" : "only the CUDA library is missing"))
    report(choose(m, 1, nothing) == built && length(said) == 1, "the default follows it: " * only(said))
    if built
        report(petsc_option("-matmatmult_backend_cpu") == "true" && petsc_option("-matptap_backend_cpu") == "0",
            "products of the GAMG on the CPU, except the ones set by the user")
    end
    report(!choose(m, 1, false) && occursin("-no_matrix_free", only(said)), "-no_matrix_free stores the matrix")
    for (name, model, ranks) in (("more than one rank", m, 2), ("periodic boundary", model(periodic_boundary = true), 1))
        report(choose(model, ranks, nothing) == built, "$name: as with 1 rank and a closed box")
    end
    report(built ? choose(ModelParameters(), 1, true) : fails(ModelParameters(), 1, true), "2D with -matrix_free: " * (built ? "matrix-free" : "stops without the library"))
    for (options, name) in (((; pc_type = nothing), "pc_type"), ((; pc_type = "lu"), "pc_type"), ((; mat_type = nothing), "mat_type"))
        report(occursin(name, matrix_free_obstacle(m, 1; options...)), "$options: stored")
    end
    for flag in (ASSEMBLY_CPU, ASSEMBLY_SETVALUES)
        flag[] = true; report(occursin("-assembly_", matrix_free_obstacle(m, 1)), matrix_free_obstacle(m, 1) * ": stored"); flag[] = false
    end
    PETSc.finalize(P)
end
main()
