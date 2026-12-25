# Experimento: pré-condicionador multigrid geométrico sem matriz (matrix-free) em Float32 numa GPU Apple (Metal.jl),
# dentro de um FGMRES em Float64 na CPU, para o solver de velocidade 3D do mandyocjll (K u = f, o passo interno do
# Uzawa). O problema é o sintético do gpu_bench (bench_stokes3d_gpu.jl): Q1, viscosidade constante por elemento,
# free slip em todas as faces, litosfera de 100 km com viscosidade "contraste x manto", zona fraca no centro e um bloco
# denso de 100 a 200 km.
#
#   julia -t 10 --project=. metal_mg.jl MALHA CONTRASTE [backend=metal|cpu] [media=arit|geo|harm] [cheb=3]
#
# A matriz em Float64 (a mesma fórmula do StokesElement3D do mandyocjll) é montada em CSR na CPU e usada no laço
# externo. O pré-condicionador (V-ciclo, Chebyshev/Jacobi, rediscretização com viscosidade média nos níveis grossos,
# fatoração de Cholesky em Float64 no nível mais grosso) roda com KernelAbstractions: na GPU Metal em Float32 ou na
# CPU (backend=cpu, Float64), para comparar o mesmo algoritmo nos dois processadores.

using KernelAbstractions, Metal, SparseArrays, LinearAlgebra, Krylov, Printf, Random
const KA = KernelAbstractions
include(joinpath(@__DIR__, "MetalMG.jl"))
using .MetalMG

# matriz da força de corpo (VfMe do StokesElement3D): 24 x 8, só nas componentes z
function body_force_matrix3(dx, dy, dz)
    g = (-sqrt(0.6), 0.0, sqrt(0.6)); w = (5 / 9, 8 / 9, 5 / 9)
    VfMe = zeros(24, 8)
    for c in 1:3, b in 1:3, a in 1:3
        gw = w[a] * w[b] * w[c] * dx * dy * dz / 8
        N = [(1 + ex * g[a]) * (1 + ey * g[b]) * (1 + ez * g[c]) / 8 for ez in (-1, 1) for ey in (-1, 1) for ex in (-1, 1)]
        for n in 1:8, j in 1:8; VfMe[3n, j] += gw * N[n] * N[j]; end
    end
    return VfMe
end

# ---- problema sintético (o mesmo do bench_stokes3d_gpu.jl) ----------------------------------------------------------
const MESHES = Dict("T" => (41, 5, 17), "S" => (201, 9, 41), "M" => (201, 21, 41), "L" => (401, 41, 81),
                    "X" => (301, 31, 61))
parse_mesh(s) = haskey(MESHES, uppercase(s)) ? MESHES[uppercase(s)] : Tuple(parse.(Int, split(lowercase(s), 'x')))

struct Problem
    nx::Int; ny::Int; nz::Int
    dx::Float64; dy::Float64; dz::Float64
    eta::Array{Float64, 3}        # viscosidade por elemento (Pa s)
    mask::Array{Float64, 4}       # (3, nx, ny, nz): 1 = livre, 0 = fixo
    f::Array{Float64, 4}          # lado direito
end

function synthetic_problem(Nx, Ny, Nz, contrast; Lx = 1600e3, Ly = 60e3, H = 300e3)
    dx, dy, dz = Lx / (Nx - 1), Ly / (Ny - 1), H / (Nz - 1)
    eta_mantle = 1e21
    depth(k) = (Nz - 1 - k) * dz; xc(i) = i * Lx / (Nx - 1)
    etan(i, j, k) = depth(k) < 100e3 ? (abs(xc(i) - Lx / 2) < 50e3 && depth(k) > 20e3 ? eta_mantle : contrast * eta_mantle) : eta_mantle
    drho(i, j, k) = abs(xc(i) - Lx / 2) < 100e3 && 100e3 <= depth(k) <= 200e3 ? -10.0 * 50.0 : 0.0
    eta = [etan(i, j, k) for i in 0:Nx-2, j in 0:Ny-2, k in 0:Nz-2]   # o elemento usa o nó do canto inferior
    mask = ones(3, Nx, Ny, Nz)
    mask[1, 1, :, :] .= 0; mask[1, Nx, :, :] .= 0
    mask[2, :, 1, :] .= 0; mask[2, :, Ny, :] .= 0
    mask[3, :, :, 1] .= 0; mask[3, :, :, Nz] .= 0
    VfMe = body_force_matrix3(dx, dy, dz)
    f = zeros(3, Nx, Ny, Nz)
    for k in 1:Nz-1, j in 1:Ny-1, i in 1:Nx-1
        de = [drho(i - 1 + bx, j - 1 + by, k - 1 + bz) for bz in 0:1 for by in 0:1 for bx in 0:1]
        fe = VfMe * de
        n = 0
        for bz in 0:1, by in 0:1, bx in 0:1
            n += 1
            for c in 1:3; f[c, i+bx, j+by, k+bz] += fe[3(n-1)+c]; end
        end
    end
    f .*= mask
    return Problem(Nx, Ny, Nz, dx, dy, dz, eta, mask, f)
end

metal_views(mg) = (vec(unsafe_wrap(Array, mg.levels[1].b)), vec(unsafe_wrap(Array, mg.levels[1].x)))

# ---- execução ------------------------------------------------------------------------------------------------------
function main(args)
    mesh = args[1]; contrast = parse(Float64, args[2])
    opt = Dict(split(a, '=')[1] => split(a, '=')[2] for a in args[3:end])
    backend_name = get(opt, "backend", "metal"); how = get(opt, "media", "arit"); cheb = parse(Int, get(opt, "cheb", "3"))
    reps = parse(Int, get(opt, "reps", "3"))
    backend, T = backend_name == "metal" ? (MetalBackend(), Float32) : (CPU(), backend_name == "cpu32" ? Float32 : Float64)
    Nx, Ny, Nz = parse_mesh(mesh)
    p = synthetic_problem(Nx, Ny, Nz, contrast)
    Kref = element_matrices3(p.dx, p.dy, p.dz)
    t_asm = @elapsed (A = assemble_csr((Nx, Ny, Nz), p.eta, Kref, p.mask))
    b = vec(p.f); n = length(b)
    t_setup = @elapsed begin
        mg = build_mg(backend, T, (p.nx, p.ny, p.nz), (p.dx, p.dy, p.dz), p.eta, p.mask; cheb, how)
        KA.synchronize(backend)
    end
    t_setup = @elapsed begin            # segunda vez, sem compilação
        mg = build_mg(backend, T, (p.nx, p.ny, p.nz), (p.dx, p.dy, p.dz), p.eta, p.mask; cheb, how)
        KA.synchronize(backend)
    end
    Pc = MGPrec(mg, p.mask; host_views = backend isa MetalBackend ? metal_views : (mg -> (vec(mg.levels[1].b), vec(mg.levels[1].x))))
    ws = FgmresWorkspace(n, n, Vector{Float64}; memory = 30)
    times, its = Float64[], Int[]
    x, stats = zeros(n), nothing
    for rep in 1:reps+1
        t = @elapsed begin
            fgmres!(ws, A, b; N = Pc, ldiv = false, restart = true, rtol = 1e-7, atol = 0.0, itmax = 2000, history = true)
            x, stats = ws.x, ws.stats
        end
        rep > 1 && (push!(times, t); push!(its, stats.niter))      # a primeira compila
    end
    y = similar(b); mul!(y, A, x); relres = norm(b - y) / norm(b)
    t_med = sort(times)[(length(times)+1)÷2]
    # tempo de uma aplicação do V-ciclo e de um produto A*x em Float64 na CPU
    z = similar(b); mul!(z, Pc, b); t_v = minimum(@elapsed(mul!(z, Pc, b)) for _ in 1:5)
    t_mv = minimum(@elapsed(mul!(y, A, x)) for _ in 1:5)
    nlev = length(mg.levels) + 1
    @printf("METAL malha=%s (%dx%dx%d, %d gdl) contraste=%.0e backend=%s T=%s media=%s cheb=%d niveis=%d threads=%d | montagem CSR %.3f s | setup MG %.3f s | solve %.3f s (%d it, res. real %.1e) | V-ciclo %.4f s | A*x f64 %.4f s | conv=%s\n",
        mesh, Nx, Ny, Nz, n, contrast, backend_name, T, how, cheb, nlev, Threads.nthreads(), t_asm, t_setup, t_med,
        its[end], relres, t_v, t_mv, stats.solved)
    csv = get(ENV, "BENCH_CSV", "")
    if !isempty(csv)
        new = !isfile(csv)
        open(csv, "a") do io
            new && println(io, "malha,gdl,contraste,backend,tipo,media,cheb,niveis,threads,montagem_s,setup_s,solve_s,its,res_real,vciclo_s,matvec_f64_s,convergiu")
            @printf(io, "%s,%d,%g,%s,%s,%s,%d,%d,%d,%.4f,%.4f,%.4f,%d,%.2e,%.5f,%.5f,%s\n", mesh, n, contrast, backend_name, T,
                how, cheb, nlev, Threads.nthreads(), t_asm, t_setup, t_med, its[end], relres, t_v, t_mv, stats.solved)
        end
    end
end

abspath(PROGRAM_FILE) == (@__FILE__) && main(ARGS)
