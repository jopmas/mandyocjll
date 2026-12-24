# O multigrid do MetalMG.jl como pré-condicionador (PCSHELL) do KSP de velocidade do mandyocjll, em 2D e em 3D.
#
# Com vários processos MPI, o V-ciclo roda só no processo 0 (há uma GPU): o resíduo é levado à ordem natural e juntado
# no processo 0, e a correção volta pelo caminho inverso. A viscosidade por elemento, as condições de contorno e a
# diagonal de K (para achar o termo do FSSA) são juntadas do mesmo jeito em cada montagem.
#
# Opções (na linha de comando, junto com as do PETSc):
#   -metal_mg                  liga o pré-condicionador (sem ela, o mandyocjll roda como sempre)
#   -metal_mg_backend cpu      o mesmo algoritmo na CPU, em Float64 (padrão: metal, Float32)
#   -metal_mg_cheb N           grau do Chebyshev (3)
#   -metal_mg_rtol R           rtol do FGMRES (padrão: o rtol do param.txt)
#   -metal_mg_check            na primeira montagem, compara K*x do PETSc com o operador do multigrid (deve dar ~1e-16)
#   -metal_mg_log ARQUIVO      CSV com uma linha por solução de velocidade (iterações e tempo)

using KernelAbstractions, Metal, LinearAlgebra, Printf, MPI, Random
const KA = KernelAbstractions
include(joinpath(@__DIR__, "MetalMG.jl"))
using .MetalMG
using Mandyocjll
const MJ = Mandyocjll
const L = MJ.LibPETSc
const P = MJ.P

Base.@kwdef mutable struct MetalPC
    backend::Any = MetalBackend()
    T::Type = Float32
    cheb::Int = 3
    rtol::Float64 = NaN
    check::Bool = false
    log::String = ""
    # estado
    prec::Any = nothing            # MGPrec (processo 0)
    nat_v::Any = nothing           # vetor natural do da_Veloc
    nat_t::Any = nothing           # vetor natural do da_Thermal
    glob_t::Any = nothing          # vetor global do da_Thermal
    sc_v::Any = nothing; zero_v::Any = nothing     # scatter natural -> processo 0 (velocidade)
    sc_t::Any = nothing; zero_t::Any = nothing     # idem (temperatura: a viscosidade)
    diag::Any = nothing            # diagonal de K (global)
    da_v::Any = nothing
    zbuf::Vector{Float64} = Float64[]
    calls::Int = 0; its_total::Int = 0; t_apply::Float64 = 0.0; t_setup::Float64 = 0.0
    solves::Int = 0
    setups::Int = 0; t_setup_first::Float64 = 0.0
    ksp::Any = nothing
    # etapa 3: memória compartilhada entre os processos (MPI-3) no lugar das dispersões para o processo 0
    shared::Bool = true
    shm::Any = nothing
    t_feed::Float64 = 0.0
    warmup::Any = nothing          # tarefa que compila o multigrid no processo 0 enquanto o modelo é montado
end
const STATE = Ref{MetalPC}()

rank0() = MPI.Comm_rank(MPI.COMM_WORLD) == 0

"global -> natural -> processo 0; devolve uma cópia do array no processo 0 (vazio nos outros)"
function gather0(da, g, nat, sc, z)
    L.DMDAGlobalToNaturalBegin(P, da, g, L.INSERT_VALUES, nat); L.DMDAGlobalToNaturalEnd(P, da, g, L.INSERT_VALUES, nat)
    L.VecScatterBegin(P, sc, nat, z, L.INSERT_VALUES, L.SCATTER_FORWARD); L.VecScatterEnd(P, sc, nat, z, L.INSERT_VALUES, L.SCATTER_FORWARD)
    return rank0() ? copy(PETSc_array(z)) : Float64[]
end
PETSc_array(v) = MJ.PETSc.with_local_array!(copy, v; write = false)

# ---- etapa 3: os processos escrevem e leem direto na memória compartilhada (MPI_Win_allocate_shared) -----------------
# Num Mac todos os processos estão no mesmo nó: o processo 0 aloca os vetores na ordem natural do DMDA, cada processo
# escreve a sua parte (a do vetor global do PETSc, que é a caixa dos seus nós) nas posições naturais, e uma barreira
# separa a escrita do V-ciclo e o V-ciclo da leitura. Sem DMDAGlobalToNatural e sem VecScatter para o processo 0.
struct SharedVec
    win::MPI.Win
    a::Vector{Float64}            # o vetor inteiro (ordem natural), visto por todos os processos
end
function SharedVec(n, comm)
    r = MPI.Comm_rank(comm)
    win, _ = MPI.Win_allocate_shared(Array{Float64}, r == 0 ? n : 0, comm)
    a = MPI.Win_shared_query(Array{Float64}, win; rank = 0)
    MPI.API.MPI_Win_lock_all(MPI.API.MPI_MODE_NOCHECK[], win)
    return SharedVec(win, a)
end
"barreira com as cercas de memória do modelo unificado do MPI (o M4 é ARM: a ordem das escritas não é garantida)"
function shm_barrier(vs::SharedVec...)
    foreach(v -> MPI.Win_sync(v.win), vs)
    MPI.Barrier(MPI.COMM_WORLD)
    foreach(v -> MPI.Win_sync(v.win), vs)
end

struct Shm
    r::SharedVec; z::SharedVec           # resíduo e correção (velocidade)
    t::SharedVec                         # campo nodal da malha térmica (a viscosidade)
    m::SharedVec; d::SharedVec           # máscara e diagonal de K
    idx_v::Vector{Int}                   # posição natural de cada entrada local do vetor global de velocidade
    idx_t::Vector{Int}                   # idem, malha térmica
end
"posições naturais (1-based) das entradas locais de um vetor global do DMDA 3D/2D, com dof graus por nó"
function natural_index(da, m, dof)
    if m.dimensions == 3
        sx, sy, sz, mx, my, mz = Int.(L.DMDAGetCorners(P, da))
        return [c + dof * (i + m.Nx * (j + m.Ny * k)) + 1 for k in sz:sz+mz-1 for j in sy:sy+my-1 for i in sx:sx+mx-1 for c in 0:dof-1]
    else
        sx, sz, _, mx, mz, _ = Int.(L.DMDAGetCorners(P, da))
        return [c + dof * (i + m.Nx * k) + 1 for k in sz:sz+mz-1 for i in sx:sx+mx-1 for c in 0:dof-1]
    end
end
function Shm(s)
    m = s.m; D = m.dimensions; comm = MPI.COMM_WORLD
    nn = D == 3 ? m.Nx * m.Ny * m.Nz : m.Nx * m.Nz
    Shm(SharedVec(D * nn, comm), SharedVec(D * nn, comm), SharedVec(nn, comm), SharedVec(D * nn, comm), SharedVec(D * nn, comm),
        natural_index(s.da_Veloc, m, D), natural_index(s.da_Thermal, m, 1))
end
"cada processo escreve a sua parte do vetor global g em sv (sem barreira)"
function put!(sv::SharedVec, idx, g)
    MJ.PETSc.with_local_array!(g; write = false) do a
        @inbounds for q in eachindex(idx); sv.a[idx[q]] = a[q]; end
    end
end
function get!(g, sv::SharedVec, idx)
    MJ.PETSc.with_local_array!(g) do a
        @inbounds for q in eachindex(idx); a[q] = sv.a[idx[q]]; end
    end
end

# diagonal de Σ η_e K_ref nos nós (para achar a diagonal extra = diag(K) - esta)
function mf_diag(nodes::NTuple{N, Int}, eta, Kref) where {N}
    D = N; d = zeros(D, nodes...)
    corners = vec(collect(Iterators.product(ntuple(_ -> 0:1, N)...)))
    for C in CartesianIndices(nodes), o in corners
        I = Tuple(C); E = I .- o
        all(1 .<= E .< nodes) || continue
        a = 1 + sum(o[k] << (k - 1) for k in 1:N)
        for c in 1:D; d[c, I...] += eta[E...] * Kref[D*(a-1)+c, D*(a-1)+c]; end
    end
    return d
end

function setup!(st::MetalPC, s)
    t0 = time()
    st.warmup === nothing || (fetch(st.warmup); st.warmup = nothing)
    m = s.m; D = m.dimensions
    m.periodic_boundary && error("-metal_mg: periodic_boundary não é suportado")
    MJ.uniform_mesh(m) || error("-metal_mg: só malhas uniformes")
    nodes = D == 2 ? (m.Nx, m.Nz) : (m.Nx, m.Ny, m.Nz)
    h = D == 2 ? (MJ.element_size_x(m), MJ.element_size_z(m)) : (MJ.element_size_x(m), MJ.element_size_y(m), MJ.element_size_z(m))
    if st.nat_v === nothing                                     # primeira vez: vetores e scatters
        st.da_v = s.da_Veloc
        st.nat_v = L.DMDACreateNaturalVector(P, s.da_Veloc); st.nat_t = L.DMDACreateNaturalVector(P, s.da_Thermal)
        st.glob_t = L.DMCreateGlobalVector(P, s.da_Thermal); st.diag = L.DMCreateGlobalVector(P, s.da_Veloc)
        st.sc_v, st.zero_v = L.VecScatterCreateToZero(P, st.nat_v)
        st.sc_t, st.zero_t = L.VecScatterCreateToZero(P, st.nat_t)
        st.ksp = s.velocity_ksp
    end
    # viscosidade (nodal, local com ghosts -> global), máscara e diagonal de K, no processo 0
    L.VecZeroEntries(P, st.glob_t)
    L.DMLocalToGlobal(P, s.da_Thermal, s.local_viscosity_factor, L.INSERT_VALUES, st.glob_t)
    L.MatGetDiagonal(P, s.velocity_stiffness_matrix, st.diag)
    if st.shared
        st.shm === nothing && (st.shm = Shm(s))
        sh = st.shm
        put!(sh.t, sh.idx_t, st.glob_t); put!(sh.m, sh.idx_v, s.velocity_bc_mask); put!(sh.d, sh.idx_v, st.diag)
        shm_barrier(sh.t, sh.m, sh.d)
        visc, mask, dK = rank0() ? (copy(sh.t.a), copy(sh.m.a), copy(sh.d.a)) : (Float64[], Float64[], Float64[])
        MPI.Barrier(MPI.COMM_WORLD)                 # ninguém reescreve antes de o processo 0 copiar
    else
        visc = gather0(s.da_Thermal, st.glob_t, st.nat_t, st.sc_t, st.zero_t)
        mask = gather0(s.da_Veloc, s.velocity_bc_mask, st.nat_v, st.sc_v, st.zero_v)
        dK = gather0(s.da_Veloc, st.diag, st.nat_v, st.sc_v, st.zero_v)
    end
    t1 = MetalMG.tic!("setup: juntar no processo 0", t0)
    if rank0()
        vn = reshape(visc, nodes)
        eta = vn[ntuple(d -> 1:nodes[d]-1, D)...]                  # o elemento usa o nó do canto inferior
        msk = reshape(mask, D, nodes...)
        Kref = D == 2 ? element_matrices2(h...) : element_matrices3(h...)
        extra = (reshape(dK, D, nodes...) .- mf_diag(nodes, eta, Kref)) .* msk
        t1 = MetalMG.tic!("setup: diagonal extra (CPU)", t1)
        # o termo extra só pode vir do FSSA: deve ser pequeno perto da diagonal (ou zero sem FSSA)
        mg = build_mg(st.backend, st.T, nodes, h, eta, msk; extra = maximum(abs, extra) > 1e-12 * maximum(abs, dK) ? extra : nothing,
                      cheb = st.cheb)
        views = st.backend isa MetalBackend ?
            (g -> (vec(unsafe_wrap(Array, g.levels[1].b)), vec(unsafe_wrap(Array, g.levels[1].x)))) :
            (g -> (vec(g.levels[1].b), vec(g.levels[1].x)))
        t1 = time()
        st.prec = MGPrec(mg, msk; host_views = views)
        length(st.zbuf) == length(mask) || (st.zbuf = zeros(length(mask)))
        st.check && check_operator(st, s, nodes, eta, Kref, msk, extra)
        st.check = false
    end
    # KSP: FGMRES (o pré-condicionador não é linear em Float32) com o PCSHELL
    L.KSPSetType(P, s.velocity_ksp, "fgmres")
    pc = L.KSPGetPC(P, s.velocity_ksp)
    L.PCSetType(P, pc, "shell")
    L.PCShellSetApply(P, pc, APPLY_PTR[])
    isnan(st.rtol) || L.KSPSetTolerances(P, s.velocity_ksp, st.rtol, 1e-50, 1e5, MJ.PInt(10000))
    st.t_setup += time() - t0
    st.setups += 1; st.setups == 1 && (st.t_setup_first = time() - t0; empty!(MetalMG.TIMES))
    return nothing
end

"processo 0: compara o operador do multigrid (Float64, CSR montado aqui) com K do PETSc nas linhas livres"
function check_operator(st, s, nodes, eta, Kref, msk, extra)
    A = assemble_csr(nodes, eta, Kref, msk, extra)
    n = length(msk)
    x = randn(n) .* vec(msk)
    y = zeros(n); mul!(y, A, x)
    xp = L.DMCreateGlobalVector(P, s.da_Veloc); yp = L.DMCreateGlobalVector(P, s.da_Veloc)
    # com 1 processo a ordem global é a natural
    MPI.Comm_size(MPI.COMM_WORLD) == 1 || (println("metal_mg_check: só com 1 processo"); return)
    MJ.PETSc.with_local_array!(a -> (a .= x), xp)
    L.MatMult(P, s.velocity_stiffness_matrix, xp, yp)
    yk = PETSc_array(yp)
    free = vec(msk) .== 1
    @printf("metal_mg_check: |K x - A_mg x| / |K x| = %.2e nas linhas livres (diagonal extra máx. %.2e da diagonal)\n",
        norm((yk .- y)[free]) / norm(yk[free]), maximum(abs, extra) / maximum(abs, A.val))
end

# PCApply(pc, x, y): y = M⁻¹ x
function pc_apply(pc::Ptr{Cvoid}, xptr::Ptr{Cvoid}, yptr::Ptr{Cvoid})::Cint
    try
        st = STATE[]
        t0 = time()
        x = L.PetscVec(P, xptr; own = false); y = L.PetscVec(P, yptr; own = false)
        if st.shared
            sh = st.shm
            put!(sh.r, sh.idx_v, x)
            shm_barrier(sh.r)
            st.t_feed += time() - t0
            rank0() && precondition!(sh.z.a, st.prec, sh.r.a)
            t1 = time()
            shm_barrier(sh.z)
            get!(y, sh.z, sh.idx_v)
            st.t_feed += time() - t1
            st.calls += 1; st.t_apply += time() - t0
            return Cint(0)
        end
        r = gather0(st.da_v, x, st.nat_v, st.sc_v, st.zero_v)
        if rank0()
            precondition!(st.zbuf, st.prec, r)
            MJ.PETSc.with_local_array!(a -> (a .= st.zbuf), st.zero_v)
        end
        L.VecScatterBegin(P, st.sc_v, st.zero_v, st.nat_v, L.INSERT_VALUES, L.SCATTER_REVERSE)
        L.VecScatterEnd(P, st.sc_v, st.zero_v, st.nat_v, L.INSERT_VALUES, L.SCATTER_REVERSE)
        L.DMDANaturalToGlobalBegin(P, st.da_v, st.nat_v, L.INSERT_VALUES, y)
        L.DMDANaturalToGlobalEnd(P, st.da_v, st.nat_v, L.INSERT_VALUES, y)
        st.calls += 1; st.t_apply += time() - t0
        return Cint(0)
    catch e
        showerror(stderr, e, catch_backtrace()); println(stderr)
        return Cint(1)
    end
end
const APPLY_PTR = Ref{Ptr{Cvoid}}(C_NULL)

"""
Compila os núcleos do multigrid num problema pequeno (3D), numa tarefa à parte no processo 0: com `julia -t 2` nesse
processo, a compilação (~5 s) acontece enquanto o modelo é montado, e não no primeiro setup, com os outros parados.
"""
function warmup(st::MetalPC)
    nodes = (17, 5, 9); h = (1.0, 1.0, 1.0)
    eta = 1 .+ rand(MersenneTwister(0), 16, 4, 8); msk = ones(3, nodes...)
    msk[:, 1, :, :] .= 0
    mg = build_mg(st.backend, st.T, nodes, h, eta, msk; cheb = st.cheb, min_dofs = 200)
    views = st.backend isa MetalBackend ?
        (g -> (vec(unsafe_wrap(Array, g.levels[1].b)), vec(unsafe_wrap(Array, g.levels[1].x)))) : (g -> (vec(g.levels[1].b), vec(g.levels[1].x)))
    p = MGPrec(mg, msk; host_views = views)
    r = randn(length(msk)); z = similar(r)
    precondition!(z, p, r)
    empty!(MetalMG.TIMES)
    return nothing
end

"Liga o pré-condicionador ao mandyocjll; options = as opções da linha de comando (as -metal_mg* são retiradas)."
function install_metal_pc!(options)
    rest = String[]; st = MetalPC(); on = false; i = 1
    while i <= length(options)
        o = options[i]
        if o == "-metal_mg"; on = true
        elseif o == "-metal_mg_check"; st.check = true
        elseif o == "-metal_mg_gather"; st.shared = false      # o caminho antigo: dispersões para o processo 0
        elseif o == "-metal_mg_backend"; b = options[i+=1]; b == "cpu" && (st.backend = CPU(); st.T = Float64)
        elseif o == "-metal_mg_cheb"; st.cheb = parse(Int, options[i+=1])
        elseif o == "-metal_mg_rtol"; st.rtol = parse(Float64, options[i+=1])
        elseif o == "-metal_mg_log"; st.log = options[i+=1]
        else push!(rest, o)
        end
        i += 1
    end
    on || return rest, nothing
    APPLY_PTR[] = @cfunction(pc_apply, Cint, (Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}))
    STATE[] = st
    MJ.VELOCITY_PC_HOOK[] = s -> setup!(st, s)
    rank0() && Threads.nthreads() > 1 && (st.warmup = Threads.@spawn warmup(st))
    return rest, st
end

function report(st::MetalPC)
    rank0() || return
    @printf("metal_mg: %d aplicações do V-ciclo, %.1f s nelas (%.2f ms cada; %s), setup %.1f s em %d (o 1º, com a compilação, %.1f s)\n",
        st.calls, st.t_apply, 1e3 * st.t_apply / max(st.calls, 1),
        st.shared ? @sprintf("memória compartilhada, %.2f ms de escrita/leitura e barreiras", 1e3st.t_feed / max(st.calls, 1)) : "dispersões para o processo 0",
        st.t_setup, st.setups, st.t_setup_first)
    for (k, v) in sort(collect(MetalMG.TIMES); by = first)
        @printf("  %-40s %7.1f ms por setup\n", k, 1e3v / max(st.setups - 1, 1))
    end
end
