# Benchmark do solver de Stokes 3D do mandyocjll (Uzawa + solver interno de velocidade, prefixo -veloc_), para
# comparar CPU e GPU só com opções do PETSc. Não altera nada em src/: inclui os arquivos do mandyocjll e monta um
# problema sintético com as malhas S, M e L do model2 (1600 x 60 x 300 km).
#
#   MANDYOCJLL_DIR=~/opt/mandyocjll mpiexec -n N julia --project=$MANDYOCJLL_DIR bench_stokes3d_gpu.jl \
#       MALHA CONTRASTE [opções do PETSc]
#
#   MALHA       S (201x9x41), M (201x21x41), L (401x41x81), T (teste, 41x5x17) ou NXxNYxNZ (ex.: 101x11x21)
#   CONTRASTE   razão entre a viscosidade máxima e a mínima (ex.: 1, 1e2, 1e4)
#
# GPU: -mat_type aijcusparse -dm_vec_type cuda      (ou -mat_type aijkokkos -dm_vec_type kokkos)
#   -mat_type é lido por MatSetFromOptions dentro de DMCreateMatrix (o DMSetMatType("aij") do stokes3d.jl é
#   sobrescrito). -dm_vec_type NÃO é lido pelo mandyocjll (não há DMSetFromOptions); este script o lê e chama
#   DMSetVecType nos dois DMDA antes de criar os vetores. É a única coisa que o script faz que o run_scenario não faz.
#
# Saída: uma linha "BENCH ..." por execução (também em CSV, se BENCH_CSV=arquivo.csv) e, com -log_view, o detalhamento
# do PETSc por estágio (Montagem, SetupPC, SolveVeloc, Uzawa).

const ROOT = get(ENV, "MANDYOCJLL_DIR", joinpath(@__DIR__, ".."))
for f in ("particle_swarm.jl", "thermal.jl", "thermal3d.jl", "stokes.jl", "stokes3d.jl")
    include(joinpath(ROOT, "src", f))
end
using Printf
median(v) = (w = sort(v); n = length(w); isodd(n) ? w[(n+1)÷2] : (w[n÷2] + w[n÷2+1]) / 2)

const MESHES = Dict("T" => (41, 5, 17), "S" => (201, 9, 41), "M" => (201, 21, 41), "L" => (401, 41, 81), "X" => (301, 31, 61))

function parse_mesh(s)
    haskey(MESHES, uppercase(s)) && return MESHES[uppercase(s)]
    n = parse.(Int, split(lowercase(s), 'x'))
    length(n) == 3 || error("malha inválida: $s")
    return Tuple(n)
end

"Valor de -opt nos argumentos (e os argumentos sem ele), para as opções que o script trata."
function take_option(args, opt, default)
    i = findfirst(==(opt), args)
    i === nothing && return default, args
    return args[i+1], [args[1:i-1]; args[i+2:end]]
end

function main()
    mesh_name, contrast = ARGS[1], parse(Float64, ARGS[2])
    petsc_args = ARGS[3:end]
    vec_type, petsc_args = take_option(petsc_args, "-dm_vec_type", "standard")
    reps, petsc_args = take_option(petsc_args, "-bench_reps", "5")
    reps = parse(Int, reps)
    PETSc.initialize(P; options = petsc_args)
    comm = MPI.COMM_WORLD; rank, np = MPI.Comm_rank(comm), MPI.Comm_size(comm)
    L = LibPETSc

    Nx, Ny, Nz = parse_mesh(mesh_name)
    Lx, Ly, H = 1600e3, 60e3, 300e3
    dz = H / (Nz - 1)
    m = ModelParameters(; dimensions = 3, Nx, Ny, Nz, Lx, Ly, domain_depth = H, use_direct_solver = false,
        solver_relative_tolerance = 1e-7, uzawa_residual_tolerance = 1e-14 * dz^2, free_surface_stabilization = false)

    dv, dT = create_velocity_mesh3d(m), create_thermal_mesh3d(m)
    L.DMSetVecType(P, dv, vec_type); L.DMSetVecType(P, dT, vec_type)   # antes de criar qualquer vetor

    # viscosidade: litosfera (0-100 km) = contraste x manto, zona fraca no centro (100 km de largura) = manto
    eta_mantle = 1e21
    depth(k) = (Nz - 1 - k) * dz
    x(i) = i * Lx / (Nx - 1)
    function eta(i, j, k)
        depth(k) < 100e3 || return eta_mantle
        abs(x(i) - Lx / 2) < 50e3 && depth(k) > 20e3 ? eta_mantle : contrast * eta_mantle
    end
    # força de corpo (density_variation = -g rho, como em calc_density_variation!): só a anomalia de um bloco mais
    # denso (+50 kg/m3) sob a zona fraca, de 100 a 200 km de profundidade
    drho(i, j, k) = abs(x(i) - Lx / 2) < 100e3 && 100e3 <= depth(k) <= 200e3 ? -10.0 * 50.0 : 0.0

    gt(f) = fill_field3!(L.DMCreateGlobalVector(P, dT), dT, f)
    V = L.DMCreateGlobalVector(P, dv); L.VecZeroEntries(P, V)
    Vn = L.DMCreateGlobalVector(P, dv); pr = L.DMCreateGlobalVector(P, dv)
    L.VecZeroEntries(P, Vn); L.VecZeroEntries(P, pr)
    viscosity, density = gt(eta), gt(drho)
    s = StokesSolver3D(m, dv, dT, V)
    K, ksp = s.velocity_stiffness_matrix, s.velocity_ksp

    stage(name) = L.PetscLogStageRegister(P, name)
    st_asm, st_setup, st_solve, st_uzawa = stage("BenchMontagem"), stage("BenchSetupPC"), stage("BenchSolveVeloc"), stage("BenchUzawa")
    clock(f) = (MPI.Barrier(comm); t = MPI.Wtime(); f(); MPI.Barrier(comm); MPI.Wtime() - t)
    in_stage(st, f) = st < 0 ? clock(f) : (L.PetscLogStagePush(P, st); r = clock(f); L.PetscLogStagePop(P); r)  # -1: sem -log_view

    # 1. montagem (Julia, na CPU; com GPU inclui a cópia da matriz para a GPU na próxima operação)
    assemble() = assemble_velocity3!(s, V, pr, viscosity, density, 0.0)
    assemble()                                                              # aquecimento (compilação do Julia)
    t_asm = minimum(in_stage(st_asm, assemble) for _ in 1:3)
    # 2. setup do precondicionador (GAMG: agregação, PtAP, estimativa de autovalores do Chebyshev)
    L.KSPSetOperators(P, ksp, K, K); L.KSPSetFromOptions(P, ksp)
    L.KSPSetTolerances(P, ksp, m.solver_relative_tolerance, 1e-50, 1e5, PInt(10000))
    t_setup_first = in_stage(st_setup, () -> L.KSPSetUp(P, ksp))
    t_setup = minimum(begin
        assemble(); L.KSPSetOperators(P, ksp, K, K)
        in_stage(st_setup, () -> L.KSPSetUp(P, ksp))
    end for _ in 1:2)
    # 3. uma solução de velocidade, K x = F (o primeiro passo do Uzawa), chute inicial zero
    b, x = s.velocity_rhs_pressure, L.DMCreateGlobalVector(P, dv)
    times, its = Float64[], Int[]
    for _ in 1:reps
        L.VecZeroEntries(P, x)
        push!(times, in_stage(st_solve, () -> solve_velocity!(s, b, x)))
        push!(its, Int(L.KSPGetIterationNumber(P, ksp)))
    end
    t_solve = median(times)
    # 4. Stokes completo (montagem + Uzawa com o solver interno), como em cada iteração não linear do mandyocjll
    skip = get(ENV, "BENCH_SKIP_UZAWA", "0") == "1"      # só a solução de velocidade (malhas grandes)
    t_uzawa = skip ? NaN : in_stage(st_uzawa, () -> stokes_solve!(s, Vn, pr, V, viscosity, density, 0.0))
    uzawa_its = skip ? 0 : s.uzawa_iterations

    ndof = 3 * Nx * Ny * Nz
    opts = join(petsc_args, " ")
    if rank == 0
        @printf("BENCH malha=%s (%dx%dx%d, %d gdl) contraste=%.0e np=%d vec=%s | montagem %.3f s | setup PC 1o %.3f s, depois %.3f s | solve veloc %.3f s (%d it) | Stokes completo %.2f s (%d it Uzawa) | %s\n",
            mesh_name, Nx, Ny, Nz, ndof, contrast, np, vec_type, t_asm, t_setup_first, t_setup, t_solve,
            round(Int, median(its)), t_uzawa, uzawa_its, opts)
        csv = get(ENV, "BENCH_CSV", "")
        if !isempty(csv)
            new = !isfile(csv)
            open(csv, "a") do io
                new && println(io, "malha,nx,ny,nz,gdl,contraste,np,vec_type,montagem_s,setup_pc_primeiro_s,setup_pc_s,solve_veloc_s,its_veloc,stokes_s,its_uzawa,opcoes")
                @printf(io, "%s,%d,%d,%d,%d,%g,%d,%s,%.4f,%.4f,%.4f,%.4f,%d,%.3f,%d,\"%s\"\n", mesh_name, Nx, Ny, Nz, ndof,
                    contrast, np, vec_type, t_asm, t_setup_first, t_setup, t_solve, round(Int, median(its)), t_uzawa, uzawa_its, opts)
            end
        end
    end
    PETSc.finalize(P)
end
main()
