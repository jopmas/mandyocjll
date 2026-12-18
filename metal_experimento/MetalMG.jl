# Multigrid geométrico sem matriz (matrix-free) para o operador de velocidade Q1 do mandyocjll, em 2D e em 3D, com
# KernelAbstractions (GPU Metal em Float32, ou CPU). É um pré-condicionador: z ≈ K⁻¹ r, aplicado a vetores Float64 na
# ordem natural do DMDA ((c, i, k) em 2D, (c, i, j, k) em 3D, c variando mais rápido).
#
# K = Σ_e η_e K_ref(dx, dy, dz) + D_extra (diagonal: o termo do FSSA), com as linhas e colunas dos graus de liberdade
# fixos trocadas pela identidade. V-ciclo: Chebyshev/Jacobi em cada nível, interpolação (bi/tri)linear e restrição
# transposta, níveis grossos rediscretizados com a média aritmética da viscosidade, D_extra levado aos níveis grossos
# pela restrição (a diagonal "agrupada" de Pᵀ D P), Cholesky em Float64 no nível mais grosso.
module MetalMG

using KernelAbstractions, SparseArrays, LinearAlgebra, Random
const KA = KernelAbstractions

const TIMES = Dict{String, Float64}()
tic!(k, t0) = (TIMES[k] = get(TIMES, k, 0.0) + time() - t0; time())
export TIMES, element_matrices2, element_matrices3, build_mg, MGPrec, precondition!, assemble_csr, SymCSR, update_mg!

# ---- elementos de referência (StokesElement e StokesElement3D do mandyocjll) ----------------------------------------
function element_matrices2(dx, dz)
    g = (-sqrt(0.6), 0.0, sqrt(0.6)); w = (5 / 9, 8 / 9, 5 / 9)
    Ke = zeros(8, 8)
    for c in 1:3, a in 1:3
        kx, kz = g[a], g[c]; gw = w[a] * w[c] * dx * dz / 4
        Nx, Nz = zeros(4), zeros(4); n = 0
        for ez in (-1, 1), ex in (-1, 1)
            n += 1
            Nx[n] = ex * (1 + ez * kz) / 2 / dx
            Nz[n] = (1 + ex * kx) * ez / 2 / dz
        end
        SN = zeros(3, 8)
        for n in 1:4
            SN[1, 2n-1] = Nx[n]; SN[2, 2n] = Nz[n]; SN[3, 2n-1] = Nz[n]; SN[3, 2n] = Nx[n]
        end
        for i in 1:8, j in 1:8
            Ke[i, j] += gw * (2SN[1, i] * SN[1, j] + 2SN[2, i] * SN[2, j] + SN[3, i] * SN[3, j])
        end
    end
    return Ke
end

function element_matrices3(dx, dy, dz)
    g = (-sqrt(0.6), 0.0, sqrt(0.6)); w = (5 / 9, 8 / 9, 5 / 9)
    Ke = zeros(24, 24)
    for c in 1:3, b in 1:3, a in 1:3
        kx, ky, kz = g[a], g[b], g[c]; gw = w[a] * w[b] * w[c] * dx * dy * dz / 8
        Nx, Ny, Nz = zeros(8), zeros(8), zeros(8); n = 0
        for ez in (-1, 1), ey in (-1, 1), ex in (-1, 1)
            n += 1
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
    end
    return Ke
end
element_matrices(h::NTuple{2}) = element_matrices2(h...)
element_matrices(h::NTuple{3}) = element_matrices3(h...)

# ---- matriz em CSR (Float64, simétrica, fixos = identidade), para o nível grosso e para o laço externo do script -----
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
to_sparse(A::SymCSR) = SparseMatrixCSC(A.n, A.n, A.rowptr, Int.(A.col), A.val)  # CSR de uma simétrica = CSC

"nodes = (nx, nz) ou (nx, ny, nz); eta por elemento; mask (D, nodes...) com 1 = livre; extra = diagonal (ou nothing)"
function assemble_csr(nodes::NTuple{N, Int}, eta, Kref, mask, extra = nothing) where {N}
    D = N                                   # graus de liberdade por nó = dimensão
    lin = LinearIndices(nodes)
    nn = prod(nodes); n = D * nn
    offs = vec(collect(Iterators.product(ntuple(_ -> -1:1, N)...)))    # vizinhos, com o primeiro índice mais rápido
    corners = vec(collect(Iterators.product(ntuple(_ -> 0:1, N)...)))
    inside(I) = all(1 .<= I .<= nodes)
    count = zeros(Int, n)
    for C in CartesianIndices(nodes)
        I = Tuple(C); m = Base.count(o -> inside(I .+ o), offs)
        for c in 1:D; count[D*(lin[C]-1)+c] = D * m; end
    end
    rowptr = [1; 1 .+ cumsum(count)]
    col = zeros(Int32, rowptr[end] - 1); val = zeros(rowptr[end] - 1)
    Threads.@threads :static for C in CartesianIndices(nodes)
        I = Tuple(C)
        loc = zeros(D, ntuple(_ -> 3, N)...)
        for c in 1:D
            r = D * (lin[C] - 1) + c; p = rowptr[r]
            fixed = mask[c, I...] == 0
            fill!(loc, 0.0)
            if !fixed
                for o in corners                                  # elementos em volta do nó
                    E = I .- o
                    all(1 .<= E .< nodes) || continue
                    a = 1 + sum(o[d] << (d - 1) for d in 1:N); e = eta[E...]
                    for b in corners
                        bb = 1 + sum(b[d] << (d - 1) for d in 1:N)
                        for d in 1:D
                            loc[d, (b .- o .+ 2)...] += e * Kref[D*(a-1)+c, D*(bb-1)+d]
                        end
                    end
                end
                extra === nothing || (loc[c, ntuple(_ -> 2, N)...] += extra[c, I...])
            end
            for o in offs
                J = I .+ o
                inside(J) || continue
                for d in 1:D
                    col[p] = D * (lin[J...] - 1) + d
                    val[p] = fixed ? (all(o .== 0) && d == c ? 1.0 : 0.0) : (mask[d, J...] == 0 ? 0.0 : loc[d, (o .+ 2)...])
                    p += 1
                end
            end
        end
    end
    return SymCSR(n, rowptr, col, val)
end

# ---- núcleos 3D -----------------------------------------------------------------------------------------------------
# Convenção: x, d, r, b têm zero nos graus de liberdade fixos, e dinv também.
const WG3 = (8, 4, 4)
const WG2 = (16, 16)

@inline function load_kref!(Kl, Kref, l, nt, nk)
    @inbounds for q in l:nt:nk
        Kl[q] = Kref[q]
    end
end

@inline function stencil3(x, eta, Kl, i, j, k, nx, ny, nz)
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
                s1 += Kl[a+1+24b] * x1 + Kl[a+1+24(b+1)] * x2 + Kl[a+1+24(b+2)] * x3
                s2 += Kl[a+2+24b] * x1 + Kl[a+2+24(b+1)] * x2 + Kl[a+2+24(b+2)] * x3
                s3 += Kl[a+3+24b] * x1 + Kl[a+3+24(b+1)] * x2 + Kl[a+3+24(b+2)] * x3
            end
            a1 += e * s1; a2 += e * s2; a3 += e * s3
        end
    end
    return a1, a2, a3
end

@inline pick(a, c) = c == 1 ? a[1] : c == 2 ? a[2] : a[3]

# mode 0: x = dold + dnew   1: x += dold + dnew   2: x += dnew   3: só r -= A dold   4: y = A x (dnew = y, dold = x)
@kernel function step3!(x, r, dnew, @Const(dold), @Const(dinv), @Const(eta), @Const(Kref), @Const(mask), @Const(xd),
                        alpha, beta, mode, nx, ny, nz)
    Kl = @localmem eltype(x) (576,)
    load_kref!(Kl, Kref, @index(Local, Linear), 128, 576)
    @synchronize
    i, j, k = @index(Global, NTuple)
    if i <= nx && j <= ny && k <= nz
        a = stencil3(dold, eta, Kl, i, j, k, nx, ny, nz)
        @inbounds for c in 1:3
            t = mask[c, i, j, k] * (pick(a, c) + xd[c, i, j, k] * dold[c, i, j, k])
            if mode == 4
                dnew[c, i, j, k] = t
            else
                rc = r[c, i, j, k] - t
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
end

@kernel function start3!(r, d, @Const(x), @Const(b), @Const(dinv), @Const(eta), @Const(Kref), @Const(mask), @Const(xd), c0, nx, ny, nz)
    Kl = @localmem eltype(x) (576,)
    load_kref!(Kl, Kref, @index(Local, Linear), 128, 576)
    @synchronize
    i, j, k = @index(Global, NTuple)
    if i <= nx && j <= ny && k <= nz
        a = stencil3(x, eta, Kl, i, j, k, nx, ny, nz)
        @inbounds for c in 1:3
            rc = b[c, i, j, k] - mask[c, i, j, k] * (pick(a, c) + xd[c, i, j, k] * x[c, i, j, k])
            r[c, i, j, k] = rc
            d[c, i, j, k] = c0 * dinv[c, i, j, k] * rc
        end
    end
end

@kernel function diag3!(dinv, @Const(eta), @Const(Kref), @Const(mask), @Const(xd), nx, ny, nz)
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
        dinv[1, i, j, k] = mask[1, i, j, k] / (d1 + xd[1, i, j, k])
        dinv[2, i, j, k] = mask[2, i, j, k] / (d2 + xd[2, i, j, k])
        dinv[3, i, j, k] = mask[3, i, j, k] / (d3 + xd[3, i, j, k])
    end
end

@inline function cweights(i, s)
    s == 1 && return (i, i, 0.0f0)
    i0 = i - 1
    iseven(i0) ? (i0 ÷ 2 + 1, i0 ÷ 2 + 1, 0.0f0) : (i0 ÷ 2 + 1, i0 ÷ 2 + 2, 0.5f0)
end

@kernel function prolong3!(xf, @Const(xc), @Const(maskf), sx, sy, sz)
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

@kernel function restrict3!(rc, @Const(rf), @Const(maskc), nxf, nyf, nzf, sx, sy, sz)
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

# ---- núcleos 2D -----------------------------------------------------------------------------------------------------
@inline function stencil2(x, eta, Kl, i, k, nx, nz)
    T = eltype(x)
    a1 = zero(T); a2 = zero(T)
    @inbounds for oz in 0:1, ox in 0:1
        ei = i - ox; ek = k - oz
        if 1 <= ei < nx && 1 <= ek < nz
            a = 2 * (ox + 2oz)
            e = eta[ei, ek]
            s1 = zero(T); s2 = zero(T)
            for bz in 0:1, bx in 0:1
                b = 2 * (bx + 2bz)
                x1 = x[1, ei+bx, ek+bz]; x2 = x[2, ei+bx, ek+bz]
                s1 += Kl[a+1+8b] * x1 + Kl[a+1+8(b+1)] * x2
                s2 += Kl[a+2+8b] * x1 + Kl[a+2+8(b+1)] * x2
            end
            a1 += e * s1; a2 += e * s2
        end
    end
    return a1, a2
end

@kernel function step2!(x, r, dnew, @Const(dold), @Const(dinv), @Const(eta), @Const(Kref), @Const(mask), @Const(xd),
                        alpha, beta, mode, nx, nz)
    Kl = @localmem eltype(x) (64,)
    load_kref!(Kl, Kref, @index(Local, Linear), 256, 64)
    @synchronize
    i, k = @index(Global, NTuple)
    if i <= nx && k <= nz
        a = stencil2(dold, eta, Kl, i, k, nx, nz)
        @inbounds for c in 1:2
            t = mask[c, i, k] * ((c == 1 ? a[1] : a[2]) + xd[c, i, k] * dold[c, i, k])
            if mode == 4
                dnew[c, i, k] = t
            else
                rc = r[c, i, k] - t
                r[c, i, k] = rc
                if mode != 3
                    dn = alpha * dold[c, i, k] + beta * dinv[c, i, k] * rc
                    dnew[c, i, k] = dn
                    if mode == 0
                        x[c, i, k] = dold[c, i, k] + dn
                    elseif mode == 1
                        x[c, i, k] += dold[c, i, k] + dn
                    else
                        x[c, i, k] += dn
                    end
                end
            end
        end
    end
end

@kernel function start2!(r, d, @Const(x), @Const(b), @Const(dinv), @Const(eta), @Const(Kref), @Const(mask), @Const(xd), c0, nx, nz)
    Kl = @localmem eltype(x) (64,)
    load_kref!(Kl, Kref, @index(Local, Linear), 256, 64)
    @synchronize
    i, k = @index(Global, NTuple)
    if i <= nx && k <= nz
        a = stencil2(x, eta, Kl, i, k, nx, nz)
        @inbounds for c in 1:2
            rc = b[c, i, k] - mask[c, i, k] * ((c == 1 ? a[1] : a[2]) + xd[c, i, k] * x[c, i, k])
            r[c, i, k] = rc
            d[c, i, k] = c0 * dinv[c, i, k] * rc
        end
    end
end

@kernel function diag2!(dinv, @Const(eta), @Const(Kref), @Const(mask), @Const(xd), nx, nz)
    i, k = @index(Global, NTuple)
    T = eltype(dinv)
    d1 = zero(T); d2 = zero(T)
    @inbounds for oz in 0:1, ox in 0:1
        ei = i - ox; ek = k - oz
        if 1 <= ei < nx && 1 <= ek < nz
            a = 2 * (ox + 2oz); e = eta[ei, ek]
            d1 += e * Kref[a+1, a+1]; d2 += e * Kref[a+2, a+2]
        end
    end
    @inbounds begin
        dinv[1, i, k] = mask[1, i, k] / (d1 + xd[1, i, k])
        dinv[2, i, k] = mask[2, i, k] / (d2 + xd[2, i, k])
    end
end

@kernel function prolong2!(xf, @Const(xc), @Const(maskf), sx, sz)
    i, k = @index(Global, NTuple)
    T = eltype(xf)
    i1, i2, wi = cweights(i, sx); k1, k2, wk = cweights(k, sz)
    wi = T(wi); wk = T(wk)
    @inbounds for c in 1:2
        v = (1 - wk) * ((1 - wi) * xc[c, i1, k1] + wi * xc[c, i2, k1]) + wk * ((1 - wi) * xc[c, i1, k2] + wi * xc[c, i2, k2])
        xf[c, i, k] += maskf[c, i, k] * v
    end
end

@kernel function restrict2!(rc, @Const(rf), @Const(maskc), nxf, nzf, sx, sz)
    I, K = @index(Global, NTuple)
    T = eltype(rc)
    @inbounds for c in 1:2
        acc = zero(T)
        for dk in -1:1, di in -1:1
            (sx == 1 && di != 0) && continue; (sz == 1 && dk != 0) && continue
            i = sx == 1 ? I : 2I - 1 + di; k = sz == 1 ? K : 2K - 1 + dk
            if 1 <= i <= nxf && 1 <= k <= nzf
                w = (di == 0 ? one(T) : T(0.5)) * (dk == 0 ? one(T) : T(0.5))
                acc += w * rf[c, i, k]
            end
        end
        rc[c, I, K] = maskc[c, I, K] * acc
    end
end

@kernel function cheb_init!(r, d, @Const(b), @Const(dinv), c0)
    q = @index(Global, Linear)
    @inbounds r[q] = b[q]
    @inbounds d[q] = c0 * dinv[q] * b[q]
end
@kernel function axpy!(y, @Const(x)); q = @index(Global, Linear); @inbounds y[q] += x[q]; end

# ---- hierarquia ------------------------------------------------------------------------------------------------------
mutable struct Level{N, A, AE, AK}
    nodes::NTuple{N, Int}
    s::NTuple{N, Int}             # fator de engrossamento para o próximo nível
    eta::AE; Kref::AK; mask::A; xd::A; dinv::A
    x::A; b::A; r::A; d::A; d2::A
    lmax::Float64
end

struct Coarse{F, A, N}
    fact::F
    x::A; b::A; mask::A
    nodes::NTuple{N, Int}
end

mutable struct MG{B, L, C}
    backend::B
    levels::Vector{L}
    coarse::C
    cheb_degree::Int
    scale::Float64                 # A_precond = A / scale
end

wg(::Level{2}) = WG2; wg(::Level{3}) = WG3
ndr(lv::Level) = ntuple(d -> cld(lv.nodes[d], wg(lv)[d]) * wg(lv)[d], length(lv.nodes))

function stencil_launch!(lv::Level{3}, be, x, r, dnew, dold, alpha, beta, mode)
    step3!(be, WG3)(x, r, dnew, dold, lv.dinv, lv.eta, lv.Kref, lv.mask, lv.xd, alpha, beta, mode, lv.nodes...; ndrange = ndr(lv))
end
function stencil_launch!(lv::Level{2}, be, x, r, dnew, dold, alpha, beta, mode)
    step2!(be, WG2)(x, r, dnew, dold, lv.dinv, lv.eta, lv.Kref, lv.mask, lv.xd, alpha, beta, mode, lv.nodes...; ndrange = ndr(lv))
end
start_launch!(lv::Level{3}, be, c0) = start3!(be, WG3)(lv.r, lv.d, lv.x, lv.b, lv.dinv, lv.eta, lv.Kref, lv.mask, lv.xd, c0, lv.nodes...; ndrange = ndr(lv))
start_launch!(lv::Level{2}, be, c0) = start2!(be, WG2)(lv.r, lv.d, lv.x, lv.b, lv.dinv, lv.eta, lv.Kref, lv.mask, lv.xd, c0, lv.nodes...; ndrange = ndr(lv))
diag_launch!(lv::Level{3}, be) = diag3!(be, (8, 4, 4))(lv.dinv, lv.eta, lv.Kref, lv.mask, lv.xd, lv.nodes...; ndrange = lv.nodes)
diag_launch!(lv::Level{2}, be) = diag2!(be, (16, 16))(lv.dinv, lv.eta, lv.Kref, lv.mask, lv.xd, lv.nodes...; ndrange = lv.nodes)
restrict_launch!(lv::Level{3}, be, rc, maskc, nc) = restrict3!(be, (8, 4, 4))(rc, lv.r, maskc, lv.nodes..., lv.s...; ndrange = nc)
restrict_launch!(lv::Level{2}, be, rc, maskc, nc) = restrict2!(be, (16, 16))(rc, lv.r, maskc, lv.nodes..., lv.s...; ndrange = nc)
prolong_launch!(lv::Level{3}, be, xc) = prolong3!(be, (8, 4, 4))(lv.x, xc, lv.mask, lv.s...; ndrange = lv.nodes)
prolong_launch!(lv::Level{2}, be, xc) = prolong2!(be, (16, 16))(lv.x, xc, lv.mask, lv.s...; ndrange = lv.nodes)

apply!(lv::Level, be, y, x) = stencil_launch!(lv, be, x, lv.r, y, x, zero(eltype(x)), zero(eltype(x)), 4)

function estimate_lmax(lv, be, T)
    v = similar(lv.x); copyto!(v, T.(rand(MersenneTwister(1), size(lv.x)...) .* Array(lv.mask)))
    w = similar(v); lam = 0.0
    for _ in 1:15
        v ./= norm(v)
        apply!(lv, be, w, v); w .*= lv.dinv
        lam = Float64(dot(v, w)); v, w = w, v
    end
    return lam
end

# média da viscosidade dos elementos filhos: "arit" (padrão), "geo" ou "harm"
function coarsen_eta(eta, s, how = "arit")
    out = zeros(size(eta) .÷ s)
    for C in CartesianIndices(out)
        I = Tuple(C)
        v = [eta[((I .- 1) .* s .+ Tuple(o))...] for o in CartesianIndices(ntuple(d -> 1:s[d], length(s)))]
        out[C] = how == "geo" ? exp(sum(log, v) / length(v)) : how == "harm" ? length(v) / sum(inv, v) : sum(v) / length(v)
    end
    return out
end
coarsen_mask(mask, s) = mask[:, ntuple(d -> 1:s[d]:size(mask, d + 1), length(s))...]
# restrição de um campo nodal (pesos 1/2 por direção engrossada), para a diagonal extra
function restrict_host(f, s, nc)
    D = size(f, 1); nf = size(f)[2:end]; N = length(s)
    out = zeros(D, nc...)
    for C in CartesianIndices(nc), c in 1:D
        I = Tuple(C); acc = 0.0
        for o in CartesianIndices(ntuple(d -> s[d] == 1 ? (0:0) : (-1:1), N))
            O = Tuple(o); J = ntuple(d -> s[d] == 1 ? I[d] : 2I[d] - 1 + O[d], N)
            all(1 .<= J .<= nf) || continue
            acc += prod(O[d] == 0 ? 1.0 : 0.5 for d in 1:N) * f[c, J...]
        end
        out[c, I...] = acc
    end
    return out
end

"""
    build_mg(backend, T, nodes, h, eta, mask; extra = nothing, cheb = 3, min_dofs = 20_000)

nodes = (nx, nz) ou (nx, ny, nz); h = tamanho do elemento (uniforme); eta (Pa s) por elemento; mask (D, nodes...)
com 1 = livre e 0 = fixo; extra = diagonal adicional (D, nodes...) nas unidades de K, ou nothing.
"""
function build_mg(backend, ::Type{T}, nodes::NTuple{N, Int}, h::NTuple{N, Float64}, eta, mask; extra = nothing,
                  cheb = 3, min_dofs = 20_000, how = "arit") where {T, N}
    D = N
    href = h[1]; emin = minimum(eta); scale = emin * href^(N - 2)
    dev(a) = (b = KA.allocate(backend, T, size(a)); copyto!(b, T.(a)); b)
    e, msk, nd, hh = eta ./ emin, Float64.(mask), nodes, h ./ href
    xd = extra === nothing ? zeros(D, nodes...) : extra .* msk ./ scale
    levels = Level[]
    coarse = nothing
    while true
        s = ntuple(d -> iseven(nd[d] - 1) ? 2 : 1, N)
        Kref = element_matrices(hh)
        t0 = time()
        if (!isempty(levels) && D * prod(nd) <= min_dofs) || all(==(1), s)
            A = to_sparse(assemble_csr(nd, e, Kref, msk, xd)); t0 = tic!("grosso: montagem", t0)
            z = KA.zeros(backend, T, D, nd...)
            coarse = Coarse(cholesky(Symmetric(A)), z, KA.zeros(backend, T, D, nd...), dev(msk), nd)
            tic!("grosso: Cholesky", t0)
            break
        end
        z = () -> KA.zeros(backend, T, D, nd...)
        lv = Level{N, typeof(z()), typeof(dev(e)), typeof(dev(Kref))}(nd, s, dev(e), dev(Kref), dev(msk), dev(xd),
                                                                      z(), z(), z(), z(), z(), z(), 0.0)
        t0 = tic!("níveis: envio", t0)
        diag_launch!(lv, backend)
        lv.lmax = estimate_lmax(lv, backend, T)
        t0 = tic!("níveis: diagonal e λmax", t0)
        push!(levels, lv)
        ndc = ntuple(d -> (nd[d] - 1) ÷ s[d] + 1, N)
        e = coarsen_eta(e, s, how); xd = restrict_host(xd, s, ndc) .* coarsen_mask(msk, s); msk = coarsen_mask(msk, s)
        tic!("níveis: engrossar η e diagonal (CPU)", t0)
        nd = ndc; hh = hh .* s
    end
    levels = [l for l in levels]
    return MG(backend, levels, coarse, cheb, scale)
end

function chebyshev!(lv::Level, be, deg, zero_guess)
    lo, hi = 0.1 * lv.lmax, 1.1 * lv.lmax
    theta, delta = (hi + lo) / 2, (hi - lo) / 2
    sigma = theta / delta; rho = 1 / sigma
    T = eltype(lv.x); n = length(lv.x)
    if zero_guess
        cheb_init!(be, 256)(lv.r, lv.d, lv.b, lv.dinv, T(1 / theta); ndrange = n)
    else
        start_launch!(lv, be, T(1 / theta))
    end
    deg == 1 && (zero_guess ? copyto!(lv.x, lv.d) : axpy!(be, 256)(lv.x, lv.d; ndrange = n))
    for step in 2:deg
        rnew = 1 / (2sigma - rho)
        mode = step == 2 ? (zero_guess ? 0 : 1) : 2
        stencil_launch!(lv, be, lv.x, lv.r, lv.d2, lv.d, T(rnew * rho), T(2rnew / delta), mode)
        lv.d, lv.d2 = lv.d2, lv.d
        rho = rnew
    end
end

function vcycle!(mg::MG, l)
    lv = mg.levels[l]; be = mg.backend; T = eltype(lv.x)
    chebyshev!(lv, be, mg.cheb_degree, true)
    stencil_launch!(lv, be, lv.x, lv.r, lv.d2, lv.d, zero(T), zero(T), 3)      # r = b - A x
    if l == length(mg.levels)
        c = mg.coarse
        restrict_launch!(lv, be, c.b, c.mask, c.nodes)
        sol = c.fact \ Float64.(vec(Array(c.b)))
        copyto!(c.x, T.(reshape(sol, size(c.x))))
        prolong_launch!(lv, be, c.x)
    else
        nv = mg.levels[l+1]
        restrict_launch!(lv, be, nv.b, nv.mask, nv.nodes)
        vcycle!(mg, l + 1)
        prolong_launch!(lv, be, nv.x)
    end
    chebyshev!(lv, be, mg.cheb_degree, false)
end

# ---- o pré-condicionador para vetores Float64 na ordem natural ------------------------------------------------------
struct MGPrec{M, V}
    mg::M
    n::Int
    fixed::Vector{Bool}
    hb::V; hx::V                   # vistas da CPU sobre b e x do nível fino (memória unificada no Metal)
end
function MGPrec(mg::MG, mask; host_views = (mg) -> (vec(mg.levels[1].b), vec(mg.levels[1].x)))
    hb, hx = host_views(mg)
    return MGPrec(mg, length(mask), Vector{Bool}(vec(mask) .== 0), hb, hx)
end
Base.size(P::MGPrec) = (P.n, P.n); Base.eltype(::MGPrec) = Float64

"z = M⁻¹ r; nos graus de liberdade fixos, z = r"
function precondition!(z::AbstractVector, P::MGPrec, r::AbstractVector)
    mg = P.mg
    nr = norm(r); nr == 0 && (fill!(z, 0); return z)
    to_prec!(P.hb, r, P.fixed, 1 / nr)
    if !isempty(mg.levels)
        vcycle!(mg, 1)
        KA.synchronize(mg.backend)
    end
    finish_prec!(z, r, P.fixed, P.hx, nr / mg.scale)
    return z
end
LinearAlgebra.mul!(z::AbstractVector, P::MGPrec, r::AbstractVector) = precondition!(z, P, r)

function to_prec!(h, r, fixed, s)
    Threads.@threads :static for i in eachindex(h); @inbounds h[i] = fixed[i] ? zero(eltype(h)) : eltype(h)(s * r[i]); end
end
function finish_prec!(z, r, fixed, h, s)
    Threads.@threads :static for i in eachindex(z); @inbounds z[i] = fixed[i] ? r[i] : s * Float64(h[i]); end
end

end # module
