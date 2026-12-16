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

# ---- elemento de referência (StokesElement3D e ElementMatrices3D do mandyocjll) -------------------------------------
function element_matrices(dx, dy, dz)
    g = (-sqrt(0.6), 0.0, sqrt(0.6)); w = (5 / 9, 8 / 9, 5 / 9)
    Ke, VfMe = zeros(24, 24), zeros(24, 8)
    for c in 1:3, b in 1:3, a in 1:3
        kx, ky, kz = g[a], g[b], g[c]; gw = w[a] * w[b] * w[c] * dx * dy * dz / 8
        N, Nx, Ny, Nz = zeros(8), zeros(8), zeros(8), zeros(8)
        n = 0
        for ez in (-1, 1), ey in (-1, 1), ex in (-1, 1)
            n += 1
            N[n] = (1 + ex * kx) * (1 + ey * ky) * (1 + ez * kz) / 8
            Nx[n] = ex * (1 + ey * ky) * (1 + ez * kz) / 4 / dx
            Ny[n] = (1 + ex * kx) * ey * (1 + ez * kz) / 4 / dy
            Nz[n] = (1 + ex * kx) * (1 + ey * ky) * ez / 4 / dz
        end
        SN = zeros(6, 24)
        for n in 1:8
            a3 = 3(n - 1)
            SN[1, a3+1] = Nx[n]; SN[2, a3+2] = Ny[n]; SN[3, a3+3] = Nz[n]
            SN[4, a3+1] = Ny[n]; SN[4, a3+2] = Nx[n]
            SN[5, a3+2] = Nz[n]; SN[5, a3+3] = Ny[n]
            SN[6, a3+1] = Nz[n]; SN[6, a3+3] = Nx[n]
        end
        for i in 1:24, j in 1:24
            Ke[i, j] += gw * (2 * (SN[1, i] * SN[1, j] + SN[2, i] * SN[2, j] + SN[3, i] * SN[3, j]) +
                              SN[4, i] * SN[4, j] + SN[5, i] * SN[5, j] + SN[6, i] * SN[6, j])
        end
        for n in 1:8, j in 1:8; VfMe[3n, j] += gw * N[n] * N[j]; end
    end
    return Ke, VfMe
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
    _, VfMe = element_matrices(dx, dy, dz)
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

# ---- matriz Float64 em CSR (simétrica: as linhas e colunas dos nós fixos viram identidade) --------------------------
struct SymCSR
    n::Int
    rowptr::Vector{Int}; col::Vector{Int32}; val::Vector{Float64}
end
Base.size(A::SymCSR) = (A.n, A.n); Base.size(A::SymCSR, i) = A.n; Base.eltype(::SymCSR) = Float64
function LinearAlgebra.mul!(y::AbstractVector, A::SymCSR, x::AbstractVector)
    Threads.@threads :static for r in 1:A.n
        s = 0.0
        @inbounds for p in A.rowptr[r]:A.rowptr[r+1]-1; s += A.val[p] * x[A.col[p]]; end
        @inbounds y[r] = s
    end
    return y
end

function assemble_csr(nx, ny, nz, eta, Kref, mask)
    nn = nx * ny * nz; n = 3nn
    node(i, j, k) = i + nx * ((j - 1) + ny * (k - 1))       # 1-based
    count = zeros(Int, n)
    for k in 1:nz, j in 1:ny, i in 1:nx
        m = (min(i + 1, nx) - max(i - 1, 1) + 1) * (min(j + 1, ny) - max(j - 1, 1) + 1) * (min(k + 1, nz) - max(k - 1, 1) + 1)
        for c in 1:3; count[3(node(i, j, k)-1)+c] = 3m; end
    end
    rowptr = [1; 1 .+ cumsum(count)]
    col = zeros(Int32, rowptr[end] - 1); val = zeros(rowptr[end] - 1)
    Threads.@threads :static for k in 1:nz
        loc = zeros(3, 3, 3, 3)
        for j in 1:ny, i in 1:nx, c in 1:3
            r = 3(node(i, j, k) - 1) + c
            p = rowptr[r]
            if mask[c, i, j, k] == 0
                for dk in -1:1, dj in -1:1, di in -1:1
                    (1 <= i + di <= nx && 1 <= j + dj <= ny && 1 <= k + dk <= nz) || continue
                    for d in 1:3
                        col[p] = 3(node(i + di, j + dj, k + dk) - 1) + d
                        val[p] = (di == 0 && dj == 0 && dk == 0 && d == c) ? 1.0 : 0.0; p += 1
                    end
                end
                continue
            end
            fill!(loc, 0.0)
            for oz in 0:1, oy in 0:1, ox in 0:1
                ei, ej, ek = i - ox, j - oy, k - oz
                (1 <= ei < nx && 1 <= ej < ny && 1 <= ek < nz) || continue
                a = 1 + ox + 2oy + 4oz; e = eta[ei, ej, ek]
                for bz in 0:1, by in 0:1, bx in 0:1
                    b = 1 + bx + 2by + 4bz
                    for d in 1:3
                        loc[d, bx - ox + 2, by - oy + 2, bz - oz + 2] += e * Kref[3(a-1)+c, 3(b-1)+d]
                    end
                end
            end
            for dk in -1:1, dj in -1:1, di in -1:1
                (1 <= i + di <= nx && 1 <= j + dj <= ny && 1 <= k + dk <= nz) || continue
                for d in 1:3
                    col[p] = 3(node(i + di, j + dj, k + dk) - 1) + d
                    val[p] = mask[d, i+di, j+dj, k+dk] == 0 ? 0.0 : loc[d, di+2, dj+2, dk+2]; p += 1
                end
            end
        end
    end
    return SymCSR(n, rowptr, col, val)
end
to_sparse(A::SymCSR) = SparseMatrixCSC(A.n, A.n, A.rowptr, Int.(A.col), A.val)  # CSR de uma simétrica = CSC

# ---- núcleos (KernelAbstractions: Metal ou CPU) ---------------------------------------------------------------------
# Convenção: x, d, r, b têm zero nos graus de liberdade fixos, e dinv também (assim as atualizações os mantêm em zero).
# A matriz de referência 24 x 24 do nível vai para a memória local (threadgroup) de cada grupo.
const WG = (8, 4, 4)

@inline function load_kref!(Kl, Kref, l)
    nt = prod(WG)
    @inbounds for q in l:nt:576
        Kl[q] = Kref[q]
    end
end

# (A x) no nó (i, j, k), sem as linhas fixas (o chamador multiplica pela máscara)
@inline function stencil(x, eta, Kl, i, j, k, nx, ny, nz)
    T = eltype(x)
    a1 = zero(T); a2 = zero(T); a3 = zero(T)
    @inbounds for oz in 0:1, oy in 0:1, ox in 0:1
        ei = i - ox; ej = j - oy; ek = k - oz
        if 1 <= ei < nx && 1 <= ej < ny && 1 <= ek < nz
            a = 3 * (ox + 2oy + 4oz)
            e = eta[ei, ej, ek]
            s1 = zero(T); s2 = zero(T); s3 = zero(T)
            for bz in 0:1, by in 0:1, bx in 0:1
                b = 3 * (bx + 2by + 4bz)
                ii = ei + bx; jj = ej + by; kk = ek + bz
                x1 = x[1, ii, jj, kk]; x2 = x[2, ii, jj, kk]; x3 = x[3, ii, jj, kk]
                # Kl é a matriz 24 x 24 em ordem de coluna: Kl[r + 24c] = K[r+1, c+1]
                s1 += Kl[a+1+24b] * x1 + Kl[a+1+24(b+1)] * x2 + Kl[a+1+24(b+2)] * x3
                s2 += Kl[a+2+24b] * x1 + Kl[a+2+24(b+1)] * x2 + Kl[a+2+24(b+2)] * x3
                s3 += Kl[a+3+24b] * x1 + Kl[a+3+24(b+1)] * x2 + Kl[a+3+24(b+2)] * x3
            end
            a1 += e * s1; a2 += e * s2; a3 += e * s3
        end
    end
    return a1, a2, a3
end

@kernel function apply_A!(y, @Const(x), @Const(eta), @Const(Kref), @Const(mask), nx, ny, nz)
    Kl = @localmem eltype(y) (576,)
    load_kref!(Kl, Kref, @index(Local, Linear))
    @synchronize
    i, j, k = @index(Global, NTuple)
    if i <= nx && j <= ny && k <= nz
        a1, a2, a3 = stencil(x, eta, Kl, i, j, k, nx, ny, nz)
        @inbounds y[1, i, j, k] = mask[1, i, j, k] * a1
        @inbounds y[2, i, j, k] = mask[2, i, j, k] * a2
        @inbounds y[3, i, j, k] = mask[3, i, j, k] * a3
    end
end

# Passo de Chebyshev: t = A dold; r -= t; dnew = alpha dold + beta dinv r; x conforme mode
#   mode 0: x = dold + dnew (primeiro passo com chute zero)   1: x += dold + dnew   2: x += dnew
#   mode 3: só r -= A dold (resíduo final)
@kernel function cheb_step!(x, r, dnew, @Const(dold), @Const(dinv), @Const(eta), @Const(Kref), @Const(mask),
                            alpha, beta, mode, nx, ny, nz)
    Kl = @localmem eltype(x) (576,)
    load_kref!(Kl, Kref, @index(Local, Linear))
    @synchronize
    i, j, k = @index(Global, NTuple)
    if i <= nx && j <= ny && k <= nz
        a = stencil(dold, eta, Kl, i, j, k, nx, ny, nz)
        @inbounds for c in 1:3
            rc = r[c, i, j, k] - mask[c, i, j, k] * (c == 1 ? a[1] : c == 2 ? a[2] : a[3])
            r[c, i, j, k] = rc
            if mode != 3
                dn = alpha * dold[c, i, j, k] + beta * dinv[c, i, j, k] * rc
                dnew[c, i, j, k] = dn
                if mode == 0
                    x[c, i, j, k] = dold[c, i, j, k] + dn
                elseif mode == 1
                    x[c, i, j, k] += dold[c, i, j, k] + dn
                else
                    x[c, i, j, k] += dn
                end
            end
        end
    end
end

# início com chute x: r = b - A x; d = c0 dinv r (x não muda aqui)
@kernel function cheb_start!(r, d, @Const(x), @Const(b), @Const(dinv), @Const(eta), @Const(Kref), @Const(mask), c0, nx, ny, nz)
    Kl = @localmem eltype(x) (576,)
    load_kref!(Kl, Kref, @index(Local, Linear))
    @synchronize
    i, j, k = @index(Global, NTuple)
    if i <= nx && j <= ny && k <= nz
        a = stencil(x, eta, Kl, i, j, k, nx, ny, nz)
        @inbounds for c in 1:3
            rc = b[c, i, j, k] - mask[c, i, j, k] * (c == 1 ? a[1] : c == 2 ? a[2] : a[3])
            r[c, i, j, k] = rc
            d[c, i, j, k] = c0 * dinv[c, i, j, k] * rc
        end
    end
end

# início com chute zero: r = b; d = c0 dinv b
@kernel function cheb_init!(r, d, @Const(b), @Const(dinv), c0)
    q = @index(Global, Linear)
    @inbounds r[q] = b[q]
    @inbounds d[q] = c0 * dinv[q] * b[q]
end

@kernel function axpy!(y, @Const(x)); q = @index(Global, Linear); @inbounds y[q] += x[q]; end

@kernel function inv_diag!(dinv, @Const(eta), @Const(Kref), @Const(mask), nx, ny, nz)
    i, j, k = @index(Global, NTuple)
    T = eltype(dinv)
    d1 = zero(T); d2 = zero(T); d3 = zero(T)
    @inbounds for oz in 0:1, oy in 0:1, ox in 0:1
        ei = i - ox; ej = j - oy; ek = k - oz
        if 1 <= ei < nx && 1 <= ej < ny && 1 <= ek < nz
            a = 3 * (ox + 2oy + 4oz); e = eta[ei, ej, ek]
            d1 += e * Kref[a+1, a+1]; d2 += e * Kref[a+2, a+2]; d3 += e * Kref[a+3, a+3]
        end
    end
    @inbounds begin
        dinv[1, i, j, k] = mask[1, i, j, k] / d1
        dinv[2, i, j, k] = mask[2, i, j, k] / d2
        dinv[3, i, j, k] = mask[3, i, j, k] / d3
    end
end

# interpolação trilinear do nível grosso para o fino; s = fator 2 ou 1 por direção
@inline function cweights(i, s)
    s == 1 && return (i, i, 0.0f0)
    i0 = i - 1
    iseven(i0) ? (i0 ÷ 2 + 1, i0 ÷ 2 + 1, 0.0f0) : (i0 ÷ 2 + 1, i0 ÷ 2 + 2, 0.5f0)
end

@kernel function prolong_add!(xf, @Const(xc), @Const(maskf), sx, sy, sz)
    i, j, k = @index(Global, NTuple)
    T = eltype(xf)
    i1, i2, wi = cweights(i, sx); j1, j2, wj = cweights(j, sy); k1, k2, wk = cweights(k, sz)
    wi = T(wi); wj = T(wj); wk = T(wk)
    @inbounds for c in 1:3
        v = (1 - wk) * ((1 - wj) * ((1 - wi) * xc[c, i1, j1, k1] + wi * xc[c, i2, j1, k1]) +
                        wj * ((1 - wi) * xc[c, i1, j2, k1] + wi * xc[c, i2, j2, k1])) +
            wk * ((1 - wj) * ((1 - wi) * xc[c, i1, j1, k2] + wi * xc[c, i2, j1, k2]) +
                  wj * ((1 - wi) * xc[c, i1, j2, k2] + wi * xc[c, i2, j2, k2]))
        xf[c, i, j, k] += maskf[c, i, j, k] * v
    end
end

# restrição = transposta da interpolação
@kernel function restrict!(rc, @Const(rf), @Const(maskc), nxf, nyf, nzf, sx, sy, sz)
    I, J, K = @index(Global, NTuple)
    T = eltype(rc)
    @inbounds for c in 1:3
        acc = zero(T)
        for dk in -1:1, dj in -1:1, di in -1:1
            (sx == 1 && di != 0) && continue; (sy == 1 && dj != 0) && continue; (sz == 1 && dk != 0) && continue
            i = sx == 1 ? I : 2I - 1 + di; j = sy == 1 ? J : 2J - 1 + dj; k = sz == 1 ? K : 2K - 1 + dk
            if 1 <= i <= nxf && 1 <= j <= nyf && 1 <= k <= nzf
                w = (di == 0 ? one(T) : T(0.5)) * (dj == 0 ? one(T) : T(0.5)) * (dk == 0 ? one(T) : T(0.5))
                acc += w * rf[c, i, j, k]
            end
        end
        rc[c, I, J, K] = maskc[c, I, J, K] * acc
    end
end

# ---- hierarquia ----------------------------------------------------------------------------------------------------
mutable struct Level{A, A3, AK}
    nx::Int; ny::Int; nz::Int
    s::NTuple{3, Int}             # fator de engrossamento para o próximo nível
    eta::A3; Kref::AK; mask::A; dinv::A
    x::A; b::A; r::A; d::A; d2::A
    lmax::Float64
end

function coarsen_eta(eta, s, how)
    nex, ney, nez = size(eta); sx, sy, sz = s
    out = zeros(nex ÷ sx, ney ÷ sy, nez ÷ sz)
    for K in axes(out, 3), J in axes(out, 2), I in axes(out, 1)
        v = [eta[(I-1)*sx+a, (J-1)*sy+b, (K-1)*sz+c] for a in 1:sx, b in 1:sy, c in 1:sz]
        out[I, J, K] = how == "geo" ? exp(sum(log, v) / length(v)) : how == "harm" ? length(v) / sum(inv, v) :
                       how == "max" ? maximum(v) : sum(v) / length(v)
    end
    return out
end

function coarsen_mask(mask, s)
    _, nx, ny, nz = size(mask); sx, sy, sz = s
    return mask[:, 1:sx:nx, 1:sy:ny, 1:sz:nz]
end

struct Coarse{F, A}
    fact::F                        # Cholesky em Float64 do nível mais grosso (CPU)
    x::A; b::A; mask::A
    dims::NTuple{3, Int}
end

struct MG{B, L, C}
    backend::B
    levels::Vector{L}
    coarse::C
    cheb_degree::Int
    scale::Float64                 # A_precond = A / scale
end

ndr(lv) = (cld(lv.nx, WG[1]) * WG[1], cld(lv.ny, WG[2]) * WG[2], cld(lv.nz, WG[3]) * WG[3])

function apply!(lv::Level, y, x, backend)
    apply_A!(backend, WG)(y, x, lv.eta, lv.Kref, lv.mask, lv.nx, lv.ny, lv.nz; ndrange = ndr(lv))
end

function estimate_lmax(lv, backend, T)
    v = similar(lv.x); copyto!(v, T.(rand(MersenneTwister(1), size(lv.x)...) .* Array(lv.mask)))
    w = similar(v); lam = 0.0
    for _ in 1:15
        v ./= norm(v)
        apply!(lv, w, v, backend); w .*= lv.dinv
        lam = Float64(dot(v, w)); v, w = w, v
    end
    return lam
end

function build_mg(p::Problem, backend, ::Type{T}; how = "arit", cheb = 3, min_dofs = 20_000) where {T}
    h = p.dx; emin = minimum(p.eta)
    dev(a) = (b = KA.allocate(backend, T, size(a)); copyto!(b, T.(a)); b)
    levels = []
    eta, mask, (nx, ny, nz), (dx, dy, dz) = p.eta ./ emin, p.mask, (p.nx, p.ny, p.nz), (p.dx, p.dy, p.dz) ./ h
    coarse = nothing
    while true
        z = () -> KA.zeros(backend, T, 3, nx, ny, nz)
        nex, ney, nez = nx - 1, ny - 1, nz - 1
        s = (iseven(nex) ? 2 : 1, iseven(ney) ? 2 : 1, iseven(nez) ? 2 : 1)
        Kref, _ = element_matrices(dx, dy, dz)
        if (!isempty(levels) && 3nx * ny * nz <= min_dofs) || s == (1, 1, 1)
            A = to_sparse(assemble_csr(nx, ny, nz, eta, Kref, mask))
            coarse = Coarse(cholesky(Symmetric(A)), z(), z(), dev(mask), (nx, ny, nz))
            break
        end
        lv = Level(nx, ny, nz, s, dev(eta), dev(Kref), dev(mask), z(), z(), z(), z(), z(), z(), 0.0)
        inv_diag!(backend, (8, 4, 4))(lv.dinv, lv.eta, lv.Kref, lv.mask, nx, ny, nz; ndrange = (nx, ny, nz))
        lv.lmax = estimate_lmax(lv, backend, T)
        push!(levels, lv)
        eta = coarsen_eta(eta, s, how); mask = coarsen_mask(mask, s)
        nx, ny, nz = (nx - 1) ÷ s[1] + 1, (ny - 1) ÷ s[2] + 1, (nz - 1) ÷ s[3] + 1
        dx, dy, dz = dx * s[1], dy * s[2], dz * s[3]
    end
    levels = [l for l in levels]
    return MG(backend, levels, coarse, cheb, emin * h)
end

# Chebyshev/Jacobi em [0.1, 1.1] x lmax, como o padrão do PETSc no GAMG
function chebyshev!(lv::Level, be, deg, zero_guess)
    lo, hi = 0.1 * lv.lmax, 1.1 * lv.lmax
    theta, delta = (hi + lo) / 2, (hi - lo) / 2
    sigma = theta / delta; rho = 1 / sigma
    T = eltype(lv.x); n = length(lv.x)
    args = (lv.eta, lv.Kref, lv.mask)
    if zero_guess
        cheb_init!(be, 256)(lv.r, lv.d, lv.b, lv.dinv, T(1 / theta); ndrange = n)
    else
        cheb_start!(be, WG)(lv.r, lv.d, lv.x, lv.b, lv.dinv, args..., T(1 / theta), lv.nx, lv.ny, lv.nz; ndrange = ndr(lv))
    end
    deg == 1 && (zero_guess ? copyto!(lv.x, lv.d) : axpy!(be, 256)(lv.x, lv.d; ndrange = n))
    for step in 2:deg
        rnew = 1 / (2sigma - rho)
        mode = step == 2 ? (zero_guess ? 0 : 1) : 2
        cheb_step!(be, WG)(lv.x, lv.r, lv.d2, lv.d, lv.dinv, args..., T(rnew * rho), T(2rnew / delta), mode,
                           lv.nx, lv.ny, lv.nz; ndrange = ndr(lv))
        lv.d, lv.d2 = lv.d2, lv.d
        rho = rnew
    end
end

# resíduo r = b - A x depois do pré-suavizador: r já é o resíduo antes do último d; falta r -= A d
function final_residual!(lv::Level, be)
    cheb_step!(be, WG)(lv.x, lv.r, lv.d2, lv.d, lv.dinv, lv.eta, lv.Kref, lv.mask, zero(eltype(lv.x)), zero(eltype(lv.x)), 3,
                       lv.nx, lv.ny, lv.nz; ndrange = ndr(lv))
end

function vcycle!(mg::MG, l)
    lv = mg.levels[l]; be = mg.backend
    chebyshev!(lv, be, mg.cheb_degree, true)
    final_residual!(lv, be)
    nxf, nyf, nzf = lv.nx, lv.ny, lv.nz; sx, sy, sz = lv.s
    if l == length(mg.levels)
        c = mg.coarse
        restrict!(be, (8, 4, 4))(c.b, lv.r, c.mask, nxf, nyf, nzf, sx, sy, sz; ndrange = c.dims)
        sol = c.fact \ Float64.(vec(Array(c.b)))
        copyto!(c.x, eltype(c.x).(reshape(sol, 3, c.dims...)))
        prolong_add!(be, (8, 4, 4))(lv.x, c.x, lv.mask, sx, sy, sz; ndrange = (nxf, nyf, nzf))
    else
        nv = mg.levels[l+1]
        restrict!(be, (8, 4, 4))(nv.b, lv.r, nv.mask, nxf, nyf, nzf, sx, sy, sz; ndrange = (nv.nx, nv.ny, nv.nz))
        vcycle!(mg, l + 1)
        prolong_add!(be, (8, 4, 4))(lv.x, nv.x, lv.mask, sx, sy, sz; ndrange = (nxf, nyf, nzf))
    end
    chebyshev!(lv, be, mg.cheb_degree, false)
end

# operador do pré-condicionador para o FGMRES: z = M^-1 r (Float64 <-> T na fronteira)
struct MGPrec{M, V}
    mg::M
    n::Int
    fixed::Vector{Bool}
    hostT::V
end
Base.size(P::MGPrec) = (P.n, P.n); Base.eltype(::MGPrec) = Float64
function LinearAlgebra.mul!(z::AbstractVector, P::MGPrec, r::AbstractVector)
    mg = P.mg; lv = mg.levels[1]
    nr = norm(r); nr == 0 && (fill!(z, 0); return z)
    # memória unificada: a CPU escreve direto no buffer da GPU (b) e lê o resultado (x), sem cópia
    hb, hx = P.hostT
    to_prec!(hb, r, P.fixed, 1 / nr)
    vcycle!(mg, 1)
    KA.synchronize(mg.backend)
    finish_prec!(z, r, P.fixed, hx, nr / mg.scale)
    return z
end
host_views(mg::MG{MetalBackend}) = (vec(unsafe_wrap(Array, mg.levels[1].b)), vec(unsafe_wrap(Array, mg.levels[1].x)))
host_views(mg::MG) = (vec(mg.levels[1].b), vec(mg.levels[1].x))
function to_prec!(h, r, fixed, s)
    Threads.@threads :static for i in eachindex(h); @inbounds h[i] = fixed[i] ? zero(eltype(h)) : eltype(h)(s * r[i]); end
end
function finish_prec!(z, r, fixed, h, s)
    Threads.@threads :static for i in eachindex(z); @inbounds z[i] = fixed[i] ? r[i] : s * Float64(h[i]); end
end

# ---- execução ------------------------------------------------------------------------------------------------------
function main(args)
    mesh = args[1]; contrast = parse(Float64, args[2])
    opt = Dict(split(a, '=')[1] => split(a, '=')[2] for a in args[3:end])
    backend_name = get(opt, "backend", "metal"); how = get(opt, "media", "arit"); cheb = parse(Int, get(opt, "cheb", "3"))
    reps = parse(Int, get(opt, "reps", "3"))
    backend, T = backend_name == "metal" ? (MetalBackend(), Float32) : (CPU(), backend_name == "cpu32" ? Float32 : Float64)
    Nx, Ny, Nz = parse_mesh(mesh)
    p = synthetic_problem(Nx, Ny, Nz, contrast)
    Kref, _ = element_matrices(p.dx, p.dy, p.dz)
    t_asm = @elapsed (A = assemble_csr(Nx, Ny, Nz, p.eta, Kref, p.mask))
    b = vec(p.f); n = length(b)
    t_setup = @elapsed begin
        mg = build_mg(p, backend, T; how, cheb)
        KA.synchronize(backend)
    end
    t_setup = @elapsed begin            # segunda vez, sem compilação
        mg = build_mg(p, backend, T; how, cheb)
        KA.synchronize(backend)
    end
    Pc = MGPrec(mg, n, Vector{Bool}(vec(p.mask) .== 0), host_views(mg))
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
