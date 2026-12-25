# Confere que a matriz e o lado direito do metal_mg.jl são os do mandyocjll (assemble_velocity3!), na malha T, com 1
# processo: compara K*x (x aleatório, zero nos nós fixos) e f.
#
#   julia --project=. validar_matriz.jl
include(joinpath(@__DIR__, "MetalMG.jl"))
using Mandyocjll, PETSc, MPI
const LibPETSc = PETSc.LibPETSc
for n in names(Mandyocjll; all = true)      # as funções internas do mandyocjll, como no bench_stokes3d_gpu.jl
    (n in (:eval, :include) || startswith(String(n), "#")) && continue
    isdefined(@__MODULE__, n) || @eval const $n = getfield(Mandyocjll, $(QuoteNode(n)))
end
module MG3
    using ..MetalMG
    src = read(joinpath(@__DIR__, "metal_mg.jl"), String)
    i = findfirst("# matriz da força de corpo", src).start; j = findfirst("metal_views(mg) =", src).start - 1
    include_string(@__MODULE__, src[i:j])
    const element_matrices3 = MetalMG.element_matrices3; const assemble_csr = MetalMG.assemble_csr
end
using LinearAlgebra, Random

PETSc.initialize(P)
L = LibPETSc
Nx, Ny, Nz = 41, 5, 17; contrast = 1e4
Lx, Ly, H = 1600e3, 60e3, 300e3; dz = H / (Nz - 1)
m = ModelParameters(; dimensions = 3, Nx, Ny, Nz, Lx, Ly, domain_depth = H, use_direct_solver = false,
    solver_relative_tolerance = 1e-7, uzawa_residual_tolerance = 1e-14 * dz^2, free_surface_stabilization = false)
dv, dT = create_velocity_mesh3d(m), create_thermal_mesh3d(m)
eta_mantle = 1e21
depth(k) = (Nz - 1 - k) * dz; x(i) = i * Lx / (Nx - 1)
eta(i, j, k) = depth(k) < 100e3 ? (abs(x(i) - Lx / 2) < 50e3 && depth(k) > 20e3 ? eta_mantle : contrast * eta_mantle) : eta_mantle
drho(i, j, k) = abs(x(i) - Lx / 2) < 100e3 && 100e3 <= depth(k) <= 200e3 ? -10.0 * 50.0 : 0.0
gt(f) = fill_field3!(L.DMCreateGlobalVector(P, dT), dT, f)
V = L.DMCreateGlobalVector(P, dv); L.VecZeroEntries(P, V); pr = L.DMCreateGlobalVector(P, dv); L.VecZeroEntries(P, pr)
s = StokesSolver3D(m, dv, dT, V)
assemble_velocity3!(s, V, pr, gt(eta), gt(drho), 0.0)
K = s.velocity_stiffness_matrix

p = MG3.synthetic_problem(Nx, Ny, Nz, contrast)
Kref = MG3.element_matrices3(p.dx, p.dy, p.dz)
A = MG3.assemble_csr((Nx, Ny, Nz), p.eta, Kref, p.mask)
n = 3Nx * Ny * Nz
free = vec(p.mask) .== 1
xr = randn(MersenneTwister(2), n) .* vec(p.mask)
xp, yp = L.DMCreateGlobalVector(P, dv), L.DMCreateGlobalVector(P, dv)
PETSc.with_local_array!(a -> (a .= xr), xp)       # 1 processo: a ordem global do DMDA é (c, i, j, k)
L.MatMult(P, K, xp, yp)
ypetsc = PETSc.with_local_array!(copy, yp; write = false)
fpetsc = PETSc.with_local_array!(copy, s.velocity_rhs_pressure; write = false)
ymine = zeros(n); mul!(ymine, A, xr)
println("K*x  (linhas livres): erro relativo = ", norm((ypetsc .- ymine)[free]) / norm(ypetsc[free]))
println("f    (linhas livres): erro relativo = ", norm((fpetsc .- vec(p.f))[free]) / norm(fpetsc[free]))
PETSc.finalize(P)
