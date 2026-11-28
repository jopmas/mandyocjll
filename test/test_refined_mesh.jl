# mpiexec -n N julia --project=. test/test_refined_mesh.jl   (or: julia --project=. test/mpirun.jl N test_refined_mesh.jl)
# Refined (non-uniform) meshes: heat, Stokes and particles against exact solutions, on meshes stretched smoothly
# (spacing varying by a factor of 3) or with a refined zone.
include("../src/particle_swarm.jl"); include("../src/thermal.jl"); include("../src/stokes.jl")
using Printf
const comm = MPI.COMM_WORLD
report(ok, s) = MPI.Comm_rank(comm) == 0 && println("RESULT ", ok ? "OK   " : "FAIL ", "np=", MPI.Comm_size(comm), " ", s)

"n nodes from a to b, stretched smoothly: x(s) = a + (b - a)(s + c sin(2 pi s)/(2 pi)), spacing ratio (1+c)/(1-c)."
stretched(a, b, n; c = 0.5) = [a + (b - a) * (s + c * sin(2pi * s) / 2pi) for s in range(0, 1, length = n)]
"Nodes with spacing h_fine in [z1, z2] and h_coarse outside, with a geometric transition (ratio 1.15)."
function zoned(a, b, z1, z2, h_fine, h_coarse; ratio = 1.15)
    h(x) = min(h_coarse, h_fine + (ratio - 1) * max(z1 - x, x - z2, 0.0))
    xs = range(a, b, length = 200_001); F = cumsum(vcat(0.0, [0.5 * (1 / h(xs[i]) + 1 / h(xs[i+1])) * step(xs) for i in 1:length(xs)-1]))
    n = round(Int, F[end]); targets = range(0, F[end], length = n + 1)
    return [a; [xs[searchsortedfirst(F, t)] for t in targets[2:end-1]]; b]
end

function max_node_error(v, da, dof, f)
    si, sk, _, mi, mk, _ = Int.(LibPETSc.DMDAGetCorners(P, da)); e = 0.0
    PETSc.with_local_array!(v; write = false) do a
        A = reshape(a, dof, mi, mk)
        for k in 1:mk, i in 1:mi; e = max(e, f(view(A, :, i, k), si + i - 1, sk + k - 1)); end
    end
    MPI.Allreduce(e, max, comm)
end

function thermal_run(m, T0, steps, dt; kappa = (i, k) -> m.thermal_diffusivity)
    dv, dT = create_velocity_mesh(m), create_thermal_mesh(m)
    g() = LibPETSc.DMCreateGlobalVector(P, dT)
    T = fill_field!(g(), dT, T0); v = fill_field!(LibPETSc.DMCreateGlobalVector(P, dv), dv, (i, k) -> (0.0, 0.0), 2)
    h, kf = fill_field!(g(), dT, (i, k) -> 0.0), fill_field!(g(), dT, kappa)
    s = ThermalSolver(m, dT, dv, T)
    for _ in 1:steps; thermal_step!(s, T, v, v, h, kf, dt); end
    return T, dT, length(s.element.table)
end

function stokes_setup(m; v0 = (i, k) -> (0.0, 0.0), eta = (i, k) -> 1.0, drho = (i, k) -> 0.0, mask = nothing)
    dv, dT = create_velocity_mesh(m), create_thermal_mesh(m)
    g(f) = fill_field!(LibPETSc.DMCreateGlobalVector(P, dT), dT, f)
    V = fill_field!(LibPETSc.DMCreateGlobalVector(P, dv), dv, v0, 2); Vn = LibPETSc.DMCreateGlobalVector(P, dv)
    pr = LibPETSc.DMCreateGlobalVector(P, dv); LibPETSc.VecCopy(P, V, Vn); LibPETSc.VecZeroEntries(P, pr)
    s = StokesSolver(m, dv, dT, V; mask)
    stokes_solve!(s, Vn, pr, V, g(eta), g(drho), 0.0)
    return Vn, dv
end

function main()
    PETSc.initialize(P)
    L = 100e3
    # 1. transient diffusion of sin(pi x/L) sin(pi z/L), fixed boundaries: decays as exp(-2 pi^2 kappa t/L^2); order 2
    errs = map((11, 21, 41)) do n
        xn, zn = stretched(0.0, L, n), stretched(-L, 0.0, n)
        m = ModelParameters(Nx = n, Nz = n, Lx = L, domain_depth = L, x_nodes = xn, z_nodes = zn, solver_relative_tolerance = 1e-13,
            temperature_bc_left = true, temperature_bc_right = true)
        t = 0.05L^2 / 1e-6; steps = 4(n - 1)
        T, d, _ = thermal_run(m, (i, k) -> 1000sinpi(xn[i+1] / L) * sinpi(-zn[k+1] / L), steps, t / steps)
        max_node_error(T, d, 1, (v, i, k) -> abs(v[1] - 1000sinpi(xn[i+1] / L) * sinpi(-zn[k+1] / L) * exp(-2pi^2 * 0.05)))
    end
    o = log2(errs[2] / errs[3])
    report(1.8 < o < 2.2, @sprintf("refined mesh (spacing x3), transient diffusion: errors %.3g %.3g %.3g, order %.2f", errs..., o))
    # 2. two layers of diffusivity 1e-6 (bottom) and 0.25e-6 (top), interface at a node: the steady state is exact at the nodes
    zn = zoned(-40e3, 0.0, -25e3, -15e3, 500.0, 4000.0); n = length(zn)
    ki = findmin(abs.(zn .+ 20e3))[2] - 1                           # node of the interface
    zi = zn[ki+1]
    # implicit Euler (theta = 1): with very long steps, Crank-Nicolson barely damps the shortest modes of the 500 m zone
    m = ModelParameters(Nx = 5, Nz = n, Lx = 10e3, domain_depth = 40e3, z_nodes = zn, solver_relative_tolerance = 1e-13,
        thermal_time_theta = 1.0)
    Ti = (1e-6 * 1000 / (zi + 40e3)) / (1e-6 / (zi + 40e3) + 0.25e-6 / -zi)   # flux continuity
    exact(z) = z < zi ? 1000 + (Ti - 1000) * (z + 40e3) / (zi + 40e3) : Ti * z / zi
    T, d, sizes = thermal_run(m, (i, k) -> k == 0 ? 1000.0 : k == n - 1 ? 0.0 : 500.0, 400, 1e14; kappa = (i, k) -> k < ki ? 1e-6 : 0.25e-6)
    e = max_node_error(T, d, 1, (v, i, k) -> abs(v[1] - exact(zn[k+1])))
    report(e < 1e-6, @sprintf("refined zone (500 m in 4 km, %d nodes, %d element sizes), two layers steady state: error %.2g of 1000", n, sizes, e))
    # 3. two-layer Couette flow (viscosities 1 and 100) on the same refined z: exact at the nodes
    zc = zoned(-1.0, 0.0, -0.6, -0.4, 0.01, 0.08); n = length(zc); kc = findmin(abs.(zc .+ 0.5))[2] - 1; zcc = zc[kc+1]
    H(z) = z <= zcc ? z + 1.0 : (zcc + 1.0) + (z - zcc) / 100
    ex(z) = H(z) / H(0.0)
    base = (; Lx = 1.0, domain_depth = 1.0, solver_relative_tolerance = 1e-13, uzawa_residual_tolerance = 1e-22, free_surface_stabilization = false)
    m = ModelParameters(; Nx = 11, Nz = n, base..., z_nodes = zc)
    Vn, dv = stokes_setup(m; v0 = (i, k) -> (k == n - 1 ? 1.0 : i in (0, 10) ? ex(zc[k+1]) : 0.0, 0.0), eta = (i, k) -> k < kc ? 1.0 : 100.0,
        mask = (i, k) -> (k == 0 || k == n - 1 || i in (0, 10)) ? (0.0, 0.0) : (1.0, 1.0))
    e = max_node_error(Vn, dv, 2, (v, i, k) -> max(abs(v[1] - ex(zc[k+1])), abs(v[2])))
    report(e < 1e-7, @sprintf("refined zone (%d nodes in z), two-layer Couette: error %.2g", n, e))
    # 4. free-slip mode rho = cos(pi x) sin(pi z) on meshes stretched in x and z; order 2
    errs = map((11, 21, 41)) do n
        xn, zn = stretched(0.0, 1.0, n), stretched(-1.0, 0.0, n)
        m = ModelParameters(; Nx = n, Nz = n, base..., x_nodes = xn, z_nodes = zn)
        Vn, dv = stokes_setup(m; drho = (i, k) -> cospi(xn[i+1]) * sinpi(zn[k+1] + 1))
        a = pi^2 / (4pi^4)
        max_node_error(Vn, dv, 2, (v, i, k) -> max(abs(v[1] + a * sinpi(xn[i+1]) * cospi(zn[k+1] + 1)),
            abs(v[2] - a * cospi(xn[i+1]) * sinpi(zn[k+1] + 1))) / a)
    end
    o = log2(errs[2] / errs[3])
    report(1.8 < o < 2.2, @sprintf("refined mesh (spacing x3), free-slip mode: relative errors %.3g %.3g %.3g, order %.2f", errs..., o))
    # 5. particles on a mesh refined in x and z: each one in its element, on the rank that owns it, none lost
    xn, zn = zoned(0.0, 400e3, 150e3, 250e3, 2e3, 10e3), zoned(-100e3, 0.0, -30e3, 0.0, 1e3, 5e3)
    m = ModelParameters(Nx = length(xn), Nz = length(zn), Lx = 400e3, domain_depth = 100e3, x_nodes = xn, z_nodes = zn,
        particles_per_element_x = 3, particles_per_element_z = 3)
    dv = create_velocity_mesh(m)
    swarm, _ = create_particle_swarm(m, dv; location = :shim)
    total = MPI.Allreduce(Int(LibPETSc.DMSwarmGetLocalSize(P, swarm)), +, comm)
    si, sk, _, mi, mk, _ = Int.(LibPETSc.DMDAGetCorners(P, dv)); bad = 0
    with_field(swarm, PIC_COORDINATES, Float64) do c
        for p in 1:length(c)÷2
            (i, rx), (k, rz) = locate_x(m, c[2p-1]), locate_z(m, c[2p])
            ok = 0 <= rx <= 1 && 0 <= rz <= 1 && si <= i < si + mi && sk <= k < sk + mk
            ok || (bad += 1)
        end
    end
    bad = MPI.Allreduce(bad, +, comm); expected = (m.Nx - 1) * (m.Nz - 1) * 9
    report(total == expected && bad == 0, @sprintf("particles on a refined mesh (%d x %d nodes): %d of %d, %d outside their element or rank",
        m.Nx, m.Nz, total, expected, bad))
    PETSc.finalize(P)
end
main()
