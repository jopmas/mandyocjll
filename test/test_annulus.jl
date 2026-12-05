# mpiexec -n N julia --project=. test/test_annulus.jl
# Annulus (geometry = annulus): Stokes against manufactured solutions in polar coordinates (eta = 1, radial body
# force only, as gravity), rigid rotation and hydrostatic balance, and steady conduction T = a + b ln(r).
# The solutions (test/annulus_solutions.jl) were derived with sympy: v_r = k g(r) sin(k theta),
# v_theta = (r g)' cos(k theta) (divergence free), with g = (r-R1)^2 (r-R2)^2 (no slip) or a cubic times
# (r-R1)(r-R2) with zero shear stress at R1 and R2 (free slip); the radial force is F_r = dp/dr - (lap v)_r.
include("../src/particle_swarm.jl"); include("../src/thermal.jl"); include("../src/stokes.jl")
include("annulus_solutions.jl")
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

const R1, R2, KMODE = 1.0, 2.0, 4
# polar position of the node (i, k): theta = (x - Lx/2)/R_outer, r = R_outer + z
polar(m, i, k) = (node_radius(m, node_z(m, k)), (node_x(m, i) - m.Lx / 2) / m.outer_radius)

function main()
    PETSc.initialize(P)
    base = (; geometry = :annulus, outer_radius = R2, domain_depth = R2 - R1, solver_relative_tolerance = 1e-13,
        uzawa_residual_tolerance = 1e-26, free_surface_stabilization = false)
    # 1-2. full ring: no slip (all of the boundary fixed, v = 0) and free slip (rotation removed)
    for (name, vr, vt, Fr) in (("no slip", noslip_vr, noslip_vt, noslip_Fr), ("free slip", freeslip_vr, freeslip_vt, freeslip_Fr))
        errs = map((17, 33, 65)) do n
            nx = 4(n - 1) + 1
            m = ModelParameters(; Nx = nx, Nz = n, Lx = 2pi * R2, periodic_boundary = true, base...,
                velocity_bc_top_tangential = name == "no slip", velocity_bc_bottom_tangential = name == "no slip")
            c = setup(m; drho = (i, k) -> Fr(polar(m, i, k)..., KMODE, R1, R2))
            solve!(c)
            scale = maximum(abs(vt(r, 0.0, KMODE, R1, R2)) for r in range(R1, R2, length = 101))
            owned(c.Vn, c.dv, 2) do v, i, k
                r, t = polar(m, i, k)
                max(abs(v[1] - vt(r, t, KMODE, R1, R2)), abs(v[2] - vr(r, t, KMODE, R1, R2))) / scale
            end
        end
        o = log2(errs[2] / errs[3])
        report(1.8 < o < 2.3 && errs[3] < 1e-2, @sprintf("full ring, %s, k = %d: relative errors %.3g %.3g %.3g, order %.2f", name, KMODE, errs..., o))
    end
    # 3. ring segment of 120 degrees with free slip at the sides (u = 0): k = 1.5 makes v_theta and the shear stress
    #    zero at theta = +-60 degrees; no slip or free slip at the top and the bottom. (A nonzero tangential velocity
    #    prescribed at the sides excites the checkerboard pressure mode of Q1-P0 in the Uzawa iterations, also in a box.)
    for (name, vr, vt, Fr, fixed) in (("no slip", noslip_vr, noslip_vt, noslip_Fr, true), ("free slip", freeslip_vr, freeslip_vt, freeslip_Fr, false))
        errs = map((17, 33, 65)) do n
            m = ModelParameters(; Nx = n, Nz = n, Lx = 2pi / 3 * R2, base..., velocity_bc_top_tangential = fixed, velocity_bc_bottom_tangential = fixed)
            c = setup(m; drho = (i, k) -> Fr(polar(m, i, k)..., 1.5, R1, R2))
            solve!(c)
            scale = maximum(abs(vt(r, 0.0, 1.5, R1, R2)) for r in range(R1, R2, length = 101))
            owned(c.Vn, c.dv, 2) do v, i, k
                r, t = polar(m, i, k)
                max(abs(v[1] - vt(r, t, 1.5, R1, R2)), abs(v[2] - vr(r, t, 1.5, R1, R2))) / scale
            end
        end
        o = log2(errs[2] / errs[3])
        report(1.8 < o < 2.3 && errs[3] < 1e-2, @sprintf("segment of 120 degrees, %s top and bottom, free slip sides: relative errors %.3g %.3g %.3g, order %.2f", name, errs..., o))
    end
    # 4. a rigid rotation is free of stress: with no slip at the bottom and the top moving at omega*R2, v = omega*r
    n = 17; m = ModelParameters(; Nx = 4(n - 1) + 1, Nz = n, Lx = 2pi * R2, periodic_boundary = true, base...,
        velocity_bc_top_tangential = true, velocity_bc_bottom_tangential = true)
    c = setup(m; v0 = (i, k) -> (k == 0 ? R1 : k == n - 1 ? R2 : 0.0, 0.0), eta = (i, k) -> 10.0^(3sin(i)))
    solve!(c)
    e = owned((v, i, k) -> max(abs(v[1] - polar(m, i, k)[1]), abs(v[2])), c.Vn, c.dv, 2)
    report(e < 1e-9, @sprintf("rigid rotation with variable viscosity: error %.3g", e))
    # 5. hydrostatic: a radial force that depends only on r gives no flow (free slip, rotation removed)
    m = ModelParameters(; Nx = 4(n - 1) + 1, Nz = n, Lx = 2pi * R2, periodic_boundary = true, base...)
    c = setup(m; drho = (i, k) -> -1.0 - polar(m, i, k)[1]^2)
    solve!(c)
    e = owned((v, i, k) -> maximum(abs, v), c.Vn, c.dv, 2)
    report(e < 1e-8, @sprintf("hydrostatic balance: max |v| = %.3g", e))
    # 6. the net rotation is removed: free slip, force of mode 1 (a rotation is not excited, but the pinned node fixes it)
    omega = net_rotation(m, c.dv, c.Vn)
    report(abs(omega) < 1e-12, @sprintf("net rotation after the solve: %.3g", omega))
    # 6b. the pinned node does not depend on the input velocity: after remove_net_rotation! its tangential velocity is
    #     -omega*r, not 0; solving again from that solution (as the next nonlinear iteration or time step does) must
    #     give the same velocity (with the value of the input at the node, the solution had a kink there)
    m = ModelParameters(; Nx = 4(n - 1) + 1, Nz = n, Lx = 2pi * R2, periodic_boundary = true, base...)
    c = setup(m; drho = (i, k) -> freeslip_Fr(polar(m, i, k)..., KMODE, R1, R2))
    solve!(c)
    first = LibPETSc.VecDuplicate(P, c.Vn); LibPETSc.VecCopy(P, c.Vn, first); LibPETSc.VecCopy(P, c.Vn, c.V)
    pin = owned((v, i, k) -> i == 1 && k == 0 ? abs(v[1]) : 0.0, c.V, c.dv, 2)
    solve!(c)
    LibPETSc.VecAXPY(P, first, -1.0, c.Vn)
    e = LibPETSc.VecNorm(P, first, LibPETSc.NORM_INFINITY) / LibPETSc.VecNorm(P, c.Vn, LibPETSc.NORM_INFINITY)
    report(e < 1e-10 && pin > 1e-3 * LibPETSc.VecNorm(P, c.Vn, LibPETSc.NORM_INFINITY),
        @sprintf("free slip ring solved again from its solution (pinned node at %.2g of the largest velocity): change %.2g", pin / LibPETSc.VecNorm(P, c.Vn, LibPETSc.NORM_INFINITY), e))
    # 7. steady conduction between T(R1) = 1 and T(R2) = 0: T = ln(R2/r)/ln(R2/R1); order 2
    errs = map((9, 17, 33)) do n
        m = ModelParameters(; Nx = 4(n - 1) + 1, Nz = n, Lx = 2pi * R2, periodic_boundary = true, base..., thermal_diffusivity = 1.0,
            thermal_time_theta = 1.0)
        dv, dT = create_velocity_mesh(m), create_thermal_mesh(m)
        gT() = LibPETSc.DMCreateGlobalVector(P, dT)
        T = fill_field!(gT(), dT, (i, k) -> k == 0 ? 1.0 : 0.0)
        v = fill_field!(LibPETSc.DMCreateGlobalVector(P, dv), dv, (i, k) -> (0.0, 0.0), 2)
        h, kf = fill_field!(gT(), dT, (i, k) -> 0.0), fill_field!(gT(), dT, (i, k) -> 1.0)
        s = ThermalSolver(m, dT, dv, T)
        for _ in 1:3; thermal_step!(s, T, v, v, h, kf, 1e6); end          # implicit, dt >> diffusion time: steady state
        owned((t, i, k) -> abs(t[1] - log(R2 / polar(m, i, k)[1]) / log(R2 / R1)), T, dT, 1)
    end
    o = log2(errs[2] / errs[3])
    report(1.8 < o < 2.3, @sprintf("steady conduction T = ln(R2/r)/ln(R2/R1): errors %.3g %.3g %.3g, order %.2f", errs..., o))
    PETSc.finalize(P)
end
main()
