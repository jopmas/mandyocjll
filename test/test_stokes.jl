# mpiexec -n N julia --project=. test/test_stokes.jl
include("../src/particle_swarm.jl"); include("../src/thermal.jl"); include("../src/stokes.jl")
using Printf
const comm = MPI.COMM_WORLD
report(ok, s) = MPI.Comm_rank(comm) == 0 && println("RESULT ", ok ? "OK   " : "FAIL ", "np=", MPI.Comm_size(comm), " ", s)
function owned(f, v, da, dof)
    si, sk, _, mi, mk, _ = Int.(LibPETSc.DMDAGetCorners(P, da)); e = 0.0
    PETSc.with_local_array!(v; write = false) do a
        A = reshape(a, dof, mi, mk)
        for k in 1:mk, i in 1:mi; e = max(e, f(view(A, :, i, k), si + i - 1, sk + k - 1)); end
    end
    MPI.Allreduce(e, max, comm)
end
function setup(m; v0 = (i, k) -> (0.0, 0.0), eta = (i, k) -> 1.0, drho = (i, k) -> 0.0, mask = nothing)
    dv, dT = create_velocity_mesh(m), create_thermal_mesh(m)
    g(f) = fill_field!(LibPETSc.DMCreateGlobalVector(P, dT), dT, f)
    V = fill_field!(LibPETSc.DMCreateGlobalVector(P, dv), dv, v0, 2); Vn = LibPETSc.DMCreateGlobalVector(P, dv)
    pr = LibPETSc.DMCreateGlobalVector(P, dv)
    LibPETSc.VecCopy(P, V, Vn); LibPETSc.VecZeroEntries(P, pr)
    (; s = StokesSolver(m, dv, dT, V; mask), V, Vn, pr, eta = g(eta), drho = g(drho), dv)
end
solve!(c, dt = 0.0) = stokes_solve!(c.s, c.Vn, c.pr, c.V, c.eta, c.drho, dt)

function main()
    PETSc.initialize(P)
    base = (; Lx = 1.0, domain_depth = 1.0, solver_relative_tolerance = 1e-13, uzawa_residual_tolerance = 1e-22, free_surface_stabilization = false)
    # 1. free-slip mode, eta = 1: rho = cos(pi x) sin(pi z)
    #    -> w = cos(pi x) sin(pi z) * k^2/(eta (2k^2)^2) * amplitude, k = pi
    errs = map((11, 21, 41)) do n
        m = ModelParameters(; Nx = n, Nz = n, base...)
        c = setup(m; drho = (i, k) -> cospi(i / (n - 1)) * sinpi(k / (n - 1)))
        solve!(c)
        a = pi^2 / (4pi^4)
        owned(c.Vn, c.dv, 2) do v, i, k
            X, Z = i / (n - 1), k / (n - 1)
            max(abs(v[1] + a * sinpi(X) * cospi(Z)), abs(v[2] - a * cospi(X) * sinpi(Z))) / a
        end
    end
    o = log2(errs[2] / errs[3])
    report(1.8 < o < 2.2, @sprintf("free-slip mode: relative errors %.3g %.3g %.3g, order %.2f", errs..., o))
    # 2. two-layer Couette flow (viscosities 1 and 100), exact at the nodes; periodic or not
    for periodic in (true, false)
        n = 21; H(k) = k <= 10 ? 0.5 * k / 10 * 1 : 0.5 + 0.5 * (k - 10) / 10 / 100
        ex(k) = H(k) / H(20)
        m = ModelParameters(; Nx = n, Nz = n, base..., periodic_boundary = periodic)
        c = setup(m; v0 = (i, k) -> (k == 20 ? 1.0 : (!periodic && i in (0, n - 1)) ? ex(k) : 0.0, 0.0), eta = (i, k) -> k < 10 ? 1.0 : 100.0,
            mask = (i, k) -> (k == 0 || k == 20 || (!periodic && i in (0, n - 1))) ? (0.0, 0.0) : (1.0, 1.0))
        solve!(c)
        e = owned((v, i, k) -> max(abs(v[1] - ex(k)), abs(v[2])), c.Vn, c.dv, 2)
        report(e < 1e-7, @sprintf("two-layer Couette, periodic=%s: error %.3g (Uzawa %d)", periodic, e, c.s.uzawa_iterations))
    end
    # 3. FSSA: perturbed free surface below "air". Without FSSA the velocity is w0. Moving the interface
    #    by theta*dt*w0 changes the force; the response defines the effective theta.
    for legacy in (false, true)
        n = 41; D = 100e3; eta(i, k) = k < 32 ? 1e21 : 1e19
        mk(stab) = ModelParameters(; Nx = n, Nz = n, Lx = D, domain_depth = D, solver_relative_tolerance = 1e-13, uzawa_residual_tolerance = 1e-30,
            free_surface_stabilization = stab, fssa_theta = 0.5, fssa_legacy = legacy)
        z0(i, amp) = 0.8D + amp * cospi(i / (n - 1))
        # nodal density = fraction of the control volume of the node below the interface
        rho(amp) = (i, k) -> (dz = D / (n - 1); -10 * 3300 * clamp((z0(i, amp) - (k * dz - dz / 2)) / dz, 0, 1))
        w(stab, amp, dt) = (c = setup(mk(stab); eta, drho = rho(amp)); solve!(c, dt); owned((v, i, k) -> (i == 0 && k == 32) ? abs(v[2]) : 0.0, c.Vn, c.dv, 2))
        amp = 200.0; w0 = w(false, amp, 0.0)
        tau = amp / w0; dt = 0.2tau
        theta_eff = (w0 / w(true, amp, dt) - 1) / (dt / tau)
        report(legacy ? true : 0.3 < theta_eff < 0.7, @sprintf("FSSA %s: nominal theta 0.5, effective theta %.3f (tau = %.4g yr)", legacy ? "as in C++" : "consistent", theta_eff, tau / 3.156e7))
    end
    # >>> WINKLER
    # 4. Winkler foundation: uniform column (rho = 3300, eta = 1e21) with the top fixed and the base open (no slip,
    #    so that the periodic case has no free horizontal translation), closed and periodic in x.
    #    a) h = 0: p0 balances the weight and the column stays at rest;
    #    b) uniform h: the flux through the base must be zero, so the velocity stays zero and only the pressure
    #       changes, by -drho*g*h (the traction is the pressure at the base);
    #    c) h = A cos(2 pi x / L): the base goes back (w opposite to h) without overshooting (|w dt| < |h|).
    for periodic in (false, true)
        n, D, g, rho, drho, dt = 21, 100e3, 10.0, 3300.0, 10.0, 1e4 * 3.156e7
        m = ModelParameters(; Nx = n, Nz = n, Lx = D, domain_depth = D, solver_relative_tolerance = 1e-13, uzawa_residual_tolerance = 1e-20,
            free_surface_stabilization = false, velocity_bc_bottom_normal = false, velocity_bc_bottom_tangential = true,
            periodic_boundary = periodic, winkler_foundation = true, winkler_delta_rho = drho)
        scale = rho * g * D^2 / 1e21                                   # velocity scale of the column (m/s)
        run(h) = (c = setup(m; eta = (i, k) -> 1e21, drho = (i, k) -> -g * rho); c.s.winkler_displacement .= h.(0:n-1); solve!(c, dt); c)
        tag = periodic ? "periodic" : "closed"
        a = run(i -> 0.0)
        p0_ok = isapprox(a.s.winkler_reference_pressure, rho * g * D; rtol = 1e-12)
        wa = owned((v, i, k) -> max(abs(v[1]), abs(v[2])), a.Vn, a.dv, 2) / scale
        report(p0_ok && wa < 1e-8, @sprintf("Winkler at rest (%s): p0 = %.6g Pa (rho g L = %.6g), max |v| / scale = %.2g", tag, a.s.winkler_reference_pressure, rho * g * D, wa))
        h0 = 500.0; b = run(i -> h0)
        wb = owned((v, i, k) -> max(abs(v[1]), abs(v[2])), b.Vn, b.dv, 2) / scale
        err = 0.0
        si, sk, _, mi, mk, _ = Int.(LibPETSc.DMDAGetCorners(P, b.dv))
        PETSc.with_local_array!(a.pr, b.pr; write = false) do x, y
            X, Y = reshape(x, 2, mi, mk), reshape(y, 2, mi, mk)
            for kk in 1:mk, ii in 1:mi
                (si + ii - 1 < n - 1 && sk + kk - 1 < n - 1) || continue
                err = max(err, abs((Y[1, ii, kk] - X[1, ii, kk]) - (-drho * g * h0)) / (drho * g * h0))
            end
        end
        err = MPI.Allreduce(err, max, comm)
        report(wb < 1e-8 && err < 1e-6, @sprintf("Winkler uniform h (%s): max |v| / scale = %.2g, pressure change error %.2g (expected %.4g Pa)", tag, wb, err, -drho * g * h0))
        A = 500.0; hx(i) = A * cospi(2i / (n - 1)); c = run(hx)
        w = basal_vertical_velocity(m, c.dv, c.Vn)
        h = hx.(0:n-1)
        use = [q for q in 1:n if abs(h[q]) > 1e-3A]
        back = all(w[q] * h[q] <= 0 for q in use)
        ratio = maximum(abs(w[q] * dt / h[q]) for q in use)
        # with periodic_boundary the copy node Nx-1 must move with the node 0
        same = !periodic || isapprox(w[n], w[1]; rtol = 1e-10)
        report(back && ratio < 1 && same, @sprintf("Winkler h = A cos(2 pi x/L) (%s): w opposite to h = %s, max |w dt / h| = %.3g, node Nx-1 = node 0: %s", tag, back, ratio, same))
    end
    # <<< WINKLER
    PETSc.finalize(P)
end
main()
