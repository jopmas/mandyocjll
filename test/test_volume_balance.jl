# mpiexec -n N julia --project=. test/test_volume_balance.jl   (or: julia --project=. test/mpirun.jl N test_volume_balance.jl)
# Net volume flux of the prescribed velocity: how it is measured (volume_imbalance), and the Uzawa iterations with it.
include("../src/particle_swarm.jl"); include("../src/thermal.jl"); include("../src/thermal3d.jl")
include("../src/stokes.jl"); include("../src/stokes3d.jl")
using Printf
const comm = MPI.COMM_WORLD
report(ok, s) = MPI.Comm_rank(comm) == 0 && println("RESULT ", ok ? "OK   " : "FAIL ", "np=", MPI.Comm_size(comm), " ", s)

"Solver with the velocity v0(i, k) or v0(i, j, k) at the boundary, and layers of viscosity 1 and 100."
function setup(m, v0)
    three = m.dimensions == 3
    dv, dT = three ? (create_velocity_mesh3d(m), create_thermal_mesh3d(m)) : (create_velocity_mesh(m), create_thermal_mesh(m))
    g(da) = LibPETSc.DMCreateGlobalVector(P, da)
    eta(k) = k < m.Nz ÷ 2 ? 1.0 : 100.0
    V = three ? fill_field3!(g(dv), dv, v0, 3) : fill_field!(g(dv), dv, v0, 2)
    visc = three ? fill_field3!(g(dT), dT, (i, j, k) -> eta(k)) : fill_field!(g(dT), dT, (i, k) -> eta(k))
    Vn, pr, drho = g(dv), g(dv), g(dT)
    LibPETSc.VecCopy(P, V, Vn); LibPETSc.VecZeroEntries(P, pr); LibPETSc.VecZeroEntries(P, drho)
    return (; s = (three ? StokesSolver3D : StokesSolver)(m, dv, dT, V), V, Vn, pr, visc, drho)
end
solve!(c) = stokes_solve!(c.s, c.Vn, c.pr, c.V, c.visc, c.drho, 0.0)
function relative_difference(a, b)
    d = LibPETSc.VecDuplicate(P, a); LibPETSc.VecCopy(P, a, d); LibPETSc.VecAXPY(P, d, -1.0, b)
    return LibPETSc.VecNorm(P, d, LibPETSc.NORM_2) / LibPETSc.VecNorm(P, b, LibPETSc.NORM_2)
end

function main()
    PETSc.initialize(P)
    n = 13
    base = (; Nx = n, Nz = n, Lx = 1.0, domain_depth = 1.0, solver_relative_tolerance = 1e-12, free_surface_stabilization = false)
    walls = (:top, :bottom, :left, :right, :front, :back)
    no_slip = NamedTuple(Symbol(:velocity_bc_, w, :_tangential) => true for w in walls)
    # outflow of 1 at x = Lx and `top` at z = 0: the box is balanced with top = -1 (inflow)
    flow2(top) = (i, k) -> (i == n - 1 ? 1.0 : 0.0, k == n - 1 ? top : 0.0)
    flow3(top) = (i, j, k) -> (i == n - 1 ? 1.0 : 0.0, 0.0, k == n - 1 ? top : 0.0)
    for (name, extra, flow) in (("2D", (;), flow2), ("3D", (; dimensions = 3, Ly = 0.5, Ny = 5), flow3))
        m = ModelParameters(; base..., no_slip..., extra..., uzawa_residual_tolerance = 1e-14)
        scale = m.dimensions == 3 ? 64.0 : 16.0
        balanced, off = setup(m, flow(-1.0)), setup(m, flow(-0.999))
        a, b = volume_imbalance(balanced.s, scale), volume_imbalance(off.s, scale)
        report(abs(a[1]) < 1e-13 && abs(b[1] - 0.001 / 0.9995) < 1e-12,
            @sprintf("%s: net flux / inflow %.1e balanced, %.6e with 0.1%% less inflow", name, a[1], b[1]))
        solve!(balanced); solve!(off)
        report(balanced.s.uzawa_residual <= 1e-14 && off.s.uzawa_iterations < 399 && b[2] <= off.s.uzawa_residual < 100b[2],
            @sprintf("%s: Uzawa %d iterations to %.1e balanced; stopped after %d with 0.1%% less inflow, residual %.2e (bound %.2e)",
                name, balanced.s.uzawa_iterations, balanced.s.uzawa_residual, off.s.uzawa_iterations, off.s.uzawa_residual, b[2]))
        d = relative_difference(off.Vn, balanced.Vn)
        report(d < 0.01, @sprintf("%s: the velocity returned after stopping is within %.1e of the balanced one", name, d))
        o = setup(ModelParameters(; base..., extra..., velocity_bc_top_normal = false), flow(0.0))
        report(volume_imbalance(o.s, scale) == (0.0, 0.0), "$name: nothing to report with an open top")
    end
    # periodic in x, and the full annulus: flow through the bottom and the top
    through(top) = (i, k) -> (0.0, k == 0 ? 1.0 : k == n - 1 ? top : 0.0)
    m = ModelParameters(; base..., periodic_boundary = true)
    a, b = (volume_imbalance(setup(m, through(t)).s, 16.0)[1] for t in (1.0, 0.99))
    report(abs(a) < 1e-13 && abs(b - (-0.01) / 0.995) < 1e-12, @sprintf("2D periodic: net flux / inflow %.1e and %.6e", a, b))
    m = ModelParameters(; base..., Nx = 49, Lx = 4pi, geometry = :annulus, outer_radius = 2.0, periodic_boundary = true)
    a, b = (volume_imbalance(setup(m, through(t)).s, 16.0)[1] for t in (0.5, 1.0))      # radii 1 and 2
    report(abs(a) < 1e-10 && abs(abs(b) - 2 / 3) < 1e-10, @sprintf("annulus: net flux / inflow %.1e and %.6e", a, b))
end
main()
