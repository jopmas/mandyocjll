# mpiexec -n N julia --project=. test/test_stokes3d.jl   (or: julia --project=. test/mpirun.jl N test_stokes3d.jl)
include("../src/particle_swarm.jl"); include("../src/thermal.jl"); include("../src/thermal3d.jl")
include("../src/stokes.jl"); include("../src/stokes3d.jl")
using Printf
const comm = MPI.COMM_WORLD
report(ok, s) = MPI.Comm_rank(comm) == 0 && println("RESULT ", ok ? "OK   " : "FAIL ", "np=", MPI.Comm_size(comm), " ", s)
function owned(f, v, da)
    e = 0.0
    PETSc.with_local_array!(v; write = false) do a
        A = owned_view3(da, a, 3)
        for k in axes(A, 4), j in axes(A, 3), i in axes(A, 2); e = max(e, f(view(A, :, i, j, k), i, j, k)); end
    end
    MPI.Allreduce(e, max, comm)
end
function setup(m; v0 = (i, j, k) -> (0.0, 0.0, 0.0), eta = (i, j, k) -> 1.0, drho = (i, j, k) -> 0.0, mask = nothing)
    dv, dT = create_velocity_mesh3d(m), create_thermal_mesh3d(m)
    g(f) = fill_field3!(LibPETSc.DMCreateGlobalVector(P, dT), dT, f)
    V = fill_field3!(LibPETSc.DMCreateGlobalVector(P, dv), dv, v0, 3); Vn = LibPETSc.DMCreateGlobalVector(P, dv)
    pr = LibPETSc.DMCreateGlobalVector(P, dv)
    LibPETSc.VecCopy(P, V, Vn); LibPETSc.VecZeroEntries(P, pr)
    (; s = StokesSolver3D(m, dv, dT, V; mask), V, Vn, pr, eta = g(eta), drho = g(drho), dv)
end
solve!(c, dt = 0.0) = stokes_solve!(c.s, c.Vn, c.pr, c.V, c.eta, c.drho, dt)

function main()
    PETSc.initialize(P)
    base = (; dimensions = 3, Lx = 1.0, Ly = 0.5, domain_depth = 1.0, solver_relative_tolerance = 1e-13,
        uzawa_residual_tolerance = 1e-22, free_surface_stabilization = false)
    # 1. free-slip mode, eta = 1, uniform in y: the 2D solution, with v = 0
    errs = map((6, 11, 21)) do n
        m = ModelParameters(; Nx = n, Ny = 4, Nz = n, base...)
        c = setup(m; drho = (i, j, k) -> cospi(i / (n - 1)) * sinpi(k / (n - 1)))
        solve!(c)
        a = pi^2 / (4pi^4)
        owned(c.Vn, c.dv) do v, i, j, k
            X, Z = i / (n - 1), k / (n - 1)
            max(abs(v[1] + a * sinpi(X) * cospi(Z)), abs(v[2]), abs(v[3] - a * cospi(X) * sinpi(Z))) / a
        end
    end
    o = log2(errs[2] / errs[3])
    report(1.8 < o < 2.2, @sprintf("3D free-slip mode: relative errors %.3g %.3g %.3g, order %.2f", errs..., o))
    # 2. two-layer Couette flow in x (viscosities 1 and 100), exact at the nodes; free slip at y = 0 and Ly
    n = 21; H(k) = k <= 10 ? 0.5 * k / 10 : 0.5 + 0.5 * (k - 10) / 10 / 100
    ex(k) = H(k) / H(20)
    m = ModelParameters(; Nx = n, Ny = 5, Nz = n, base...)
    c = setup(m; v0 = (i, j, k) -> (k == 20 ? 1.0 : i in (0, n - 1) ? ex(k) : 0.0, 0.0, 0.0), eta = (i, j, k) -> k < 10 ? 1.0 : 100.0,
        mask = (i, j, k) -> (k == 0 || k == 20 || i in (0, n - 1)) ? (0.0, 0.0, 0.0) : j in (0, 4) ? (1.0, 0.0, 1.0) : (1.0, 1.0, 1.0))
    solve!(c)
    e = owned((v, i, j, k) -> max(abs(v[1] - ex(k)), abs(v[2]), abs(v[3])), c.Vn, c.dv)
    report(e < 1e-7, @sprintf("3D two-layer Couette: error %.3g (Uzawa %d)", e, c.s.uzawa_iterations))
    # 3. the same with periodic_boundary (no boundary in x)
    m = ModelParameters(; Nx = n, Ny = 5, Nz = n, base..., periodic_boundary = true)
    c = setup(m; v0 = (i, j, k) -> (k == 20 ? 1.0 : 0.0, 0.0, 0.0), eta = (i, j, k) -> k < 10 ? 1.0 : 100.0,
        mask = (i, j, k) -> (k == 0 || k == 20) ? (0.0, 0.0, 0.0) : j in (0, 4) ? (1.0, 0.0, 1.0) : (1.0, 1.0, 1.0))
    solve!(c)
    e = owned((v, i, j, k) -> max(abs(v[1] - ex(k)), abs(v[2]), abs(v[3])), c.Vn, c.dv)
    report(e < 1e-7, @sprintf("3D two-layer Couette, periodic: error %.3g (Uzawa %d)", e, c.s.uzawa_iterations))
    # 4. periodic, free-slip mode shifted in x (sin instead of cos): the mode is periodic in x, the walls are not
    # needed; u is fixed (exact) on the plane x = 0 only to remove the uniform translation in x, which is free
    a = pi^2 / (4pi^4)                           # kx = pi (wavelength 2 = Lx), kz = pi: same amplitude as test 1
    errs = map((11, 21, 41)) do n
        m = ModelParameters(; Nx = n, Ny = 3, Nz = n, base..., Lx = 2.0, periodic_boundary = true)
        c = setup(m; drho = (i, j, k) -> sinpi(2(i / (n - 1))) * sinpi(k / (n - 1)),
            v0 = (i, j, k) -> (i == 0 ? a * cospi(k / (n - 1)) : 0.0, 0.0, 0.0),
            mask = (i, j, k) -> (i == 0 ? 0.0 : 1.0, j in (0, 2) ? 0.0 : 1.0, k in (0, n - 1) ? 0.0 : 1.0))
        solve!(c)
        owned(c.Vn, c.dv) do v, i, j, k
            X, Z = 2i / (n - 1), k / (n - 1)
            max(abs(v[1] - a * cospi(X) * cospi(Z)), abs(v[2]), abs(v[3] - a * sinpi(X) * sinpi(Z))) / a
        end
    end
    o = log2(errs[2] / errs[3])
    report(1.8 < o < 2.2, @sprintf("3D periodic free-slip mode: relative errors %.3g %.3g %.3g, order %.2f", errs..., o))
    # >>> WINKLER
    # 4. Winkler foundation in 3D, the checks of test_stokes.jl: column at rest, uniform h (pressure shifted by
    #    -drho*g*h, no flow), h = A cos(2 pi x/Lx) cos(2 pi y/Ly) (w opposite to h, |w dt| < |h|); closed and periodic in x
    for periodic in (false, true)
        nx, ny, nz, D, g, rho, drho, dt = 9, 5, 9, 100e3, 10.0, 3300.0, 10.0, 1e4 * 3.156e7
        m = ModelParameters(; dimensions = 3, Nx = nx, Ny = ny, Nz = nz, Lx = D, Ly = 0.5D, domain_depth = D, solver_relative_tolerance = 1e-13,
            uzawa_residual_tolerance = 1e-10, free_surface_stabilization = false, velocity_bc_bottom_normal = false,
            velocity_bc_bottom_tangential = true, periodic_boundary = periodic, winkler_foundation = true, winkler_delta_rho = drho)
        scale = rho * g * D^2 / 1e21
        idx = [(i, j) for j in 0:ny-1 for i in 0:nx-1]                 # order of h: i + j*Nx
        run(h) = (c = setup(m; eta = (i, j, k) -> 1e21, drho = (i, j, k) -> -g * rho); c.s.winkler_displacement .= [h(i, j) for (i, j) in idx]; solve!(c, dt); c)
        tag = periodic ? "periodic" : "closed"
        a = run((i, j) -> 0.0)
        p0_ok = isapprox(a.s.winkler_reference_pressure, rho * g * D; rtol = 1e-12)
        wa = owned((v, i, j, k) -> maximum(abs, v), a.Vn, a.dv) / scale
        report(p0_ok && wa < 1e-8, @sprintf("3D Winkler at rest (%s): p0 = %.6g Pa (rho g L = %.6g), max |v| / scale = %.2g", tag, a.s.winkler_reference_pressure, rho * g * D, wa))
        h0 = 500.0; b = run((i, j) -> h0)
        wb = owned((v, i, j, k) -> maximum(abs, v), b.Vn, b.dv) / scale
        dp = LibPETSc.DMCreateGlobalVector(P, b.dv); LibPETSc.VecWAXPY(P, dp, -1.0, a.pr, b.pr)
        err = owned((v, i, j, k) -> v[1] == 0 ? 0.0 : abs(v[1] + drho * g * h0) / (drho * g * h0), dp, b.dv)
        report(wb < 1e-8 && err < 1e-6, @sprintf("3D Winkler uniform h (%s): max |v| / scale = %.2g, pressure change error %.2g", tag, wb, err))
        A = 500.0; hxy(i, j) = A * cospi(2i / (nx - 1)) * cospi(2j / (ny - 1)); c = run(hxy)
        w = basal_vertical_velocity(m, c.dv, c.Vn); h = [hxy(i, j) for (i, j) in idx]
        use = [q for q in eachindex(h) if abs(h[q]) > 1e-3A]
        back = all(w[q] * h[q] <= 0 for q in use)
        ratio = maximum(abs(w[q] * dt / h[q]) for q in use)
        report(back && ratio < 1, @sprintf("3D Winkler h = A cos cos (%s): w opposite to h = %s, max |w dt / h| = %.3g", tag, back, ratio))
    end
    # 5. the two assemblies on the CPU (COO, the default, and MatSetValuesLocal) give the same solution with the spring
    #    (theta = 1, h varying in x and y), the FSSA and viscosity contrasts
    for periodic in (false, true)
        nx, ny, nz, D, g, dt = 9, 5, 7, 100e3, 10.0, 1e5 * 3.156e7
        m = ModelParameters(; dimensions = 3, Nx = nx, Ny = ny, Nz = nz, Lx = D, Ly = 0.5D, domain_depth = D, solver_relative_tolerance = 1e-13,
            uzawa_residual_tolerance = 1e-10, velocity_bc_bottom_normal = false, velocity_bc_bottom_tangential = true,
            periodic_boundary = periodic, winkler_foundation = true, winkler_delta_rho = 300.0)
        function run_assembly(setvalues)
            c = setup(m; eta = (i, j, k) -> k < 3 ? 1e20 : 1e22, drho = (i, j, k) -> -g * (3300.0 - 50k + 20cospi(2i / (nx - 1))))
            c.s.winkler_displacement .= [300cospi(2i / (nx - 1)) + 100j for j in 0:ny-1 for i in 0:nx-1]
            ASSEMBLY_SETVALUES[] = setvalues
            try solve!(c, dt) finally ASSEMBLY_SETVALUES[] = false end
            return c
        end
        a, b = run_assembly(false), run_assembly(true)
        size_v = owned((v, i, j, k) -> maximum(abs, v), b.Vn, b.dv)
        LibPETSc.VecAXPY(P, a.Vn, -1.0, b.Vn)
        e = owned((v, i, j, k) -> maximum(abs, v), a.Vn, a.dv) / size_v
        report(size_v > 0 && e < 1e-8, @sprintf("3D Winkler, COO and MatSetValuesLocal assemblies (%s): relative difference %.2g", periodic ? "periodic" : "closed", e))
    end
    # <<< WINKLER
    PETSc.finalize(P)
end
main()
