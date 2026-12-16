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

using KernelAbstractions, Metal, LinearAlgebra, Printf, MPI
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
    ksp::Any = nothing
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
    visc = gather0(s.da_Thermal, st.glob_t, st.nat_t, st.sc_t, st.zero_t)
    mask = gather0(s.da_Veloc, s.velocity_bc_mask, st.nat_v, st.sc_v, st.zero_v)
    L.MatGetDiagonal(P, s.velocity_stiffness_matrix, st.diag)
    dK = gather0(s.da_Veloc, st.diag, st.nat_v, st.sc_v, st.zero_v)
    if rank0()
        vn = reshape(visc, nodes)
        eta = vn[ntuple(d -> 1:nodes[d]-1, D)...]                  # o elemento usa o nó do canto inferior
        msk = reshape(mask, D, nodes...)
        Kref = D == 2 ? element_matrices2(h...) : element_matrices3(h...)
        extra = (reshape(dK, D, nodes...) .- mf_diag(nodes, eta, Kref)) .* msk
        # o termo extra só pode vir do FSSA: deve ser pequeno perto da diagonal (ou zero sem FSSA)
        mg = build_mg(st.backend, st.T, nodes, h, eta, msk; extra = maximum(abs, extra) > 1e-12 * maximum(abs, dK) ? extra : nothing,
                      cheb = st.cheb)
        views = st.backend isa MetalBackend ?
            (g -> (vec(unsafe_wrap(Array, g.levels[1].b)), vec(unsafe_wrap(Array, g.levels[1].x)))) :
            (g -> (vec(g.levels[1].b), vec(g.levels[1].x)))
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

"Liga o pré-condicionador ao mandyocjll; options = as opções da linha de comando (as -metal_mg* são retiradas)."
function install_metal_pc!(options)
    rest = String[]; st = MetalPC(); on = false; i = 1
    while i <= length(options)
        o = options[i]
        if o == "-metal_mg"; on = true
        elseif o == "-metal_mg_check"; st.check = true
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
    return rest, st
end

function report(st::MetalPC)
    rank0() || return
    @printf("metal_mg: %d aplicações do V-ciclo, %.1f s nelas (%.2f ms cada), setup %.1f s\n",
        st.calls, st.t_apply, 1e3 * st.t_apply / max(st.calls, 1), st.t_setup)
end
