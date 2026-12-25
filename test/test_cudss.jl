# Direct solver of the velocity on the GPU (csrc/cudss_solver.cu), against MUMPS:
#   julia --project=. test/test_cudss.jl                                     on a GPU (needs csrc/libmandyoc_cudss.so)
#   julia --project=. test/mock/build.jl cudss /tmp/mock.so
#   julia --project=. test/test_cudss.jl /tmp/mock.so                        without one: the same code with CHOLMOD and UMFPACK
# One application of the factorization to an arbitrary right-hand side (fixed nodes and periodic copies included), again after the
# viscosity changes, and the cases that need LU: the temperature and a block that is not positive definite.
include("../src/particle_swarm.jl"); include("../src/thermal.jl"); include("../src/thermal3d.jl")
include("../src/stokes.jl"); include("../src/stokes3d.jl")
using Printf
const MOCK = !isempty(ARGS)
MOCK ? (CUDSS_LIBRARY[] = abspath(ARGS[1])) : (DM_VEC_TYPE[] = "cuda"; use_host_arrays!())
const DT = 1e4 * 3.156e7

"Backward error |K x - b| / (|K| |x|) of x = K^-1 b with one solve of the factorization (no Krylov iterations), and x. `product` is the matrix of K x."
function residual(ksp, A, b; product = A)
    x, r = LibPETSc.VecDuplicate(P, b), LibPETSc.VecDuplicate(P, b)
    LibPETSc.KSPSetOperators(P, ksp, A, A); LibPETSc.KSPSetUp(P, ksp)
    LibPETSc.KSPSolve(P, ksp, b, x)
    LibPETSc.MatMult(P, product, x, r); LibPETSc.VecAXPY(P, r, -1.0, b)
    norm(v) = LibPETSc.VecNorm(P, v, LibPETSc.NORM_2)
    return norm(r) / (LibPETSc.MatNorm(P, A, LibPETSc.NORM_INFINITY) * norm(x)), x
end
function direct_ksp(package)
    ksp = LibPETSc.KSPCreate(P, MPI.COMM_WORLD); LibPETSc.KSPSetType(P, ksp, "preonly")
    pc = LibPETSc.KSPGetPC(P, ksp); LibPETSc.PCSetType(P, pc, "lu"); LibPETSc.PCFactorSetMatSolverType(P, pc, package)
    return ksp
end
function difference(x, y)
    n = LibPETSc.VecNorm(P, y, LibPETSc.NORM_2); LibPETSc.VecAXPY(P, x, -1.0, y)
    return LibPETSc.VecNorm(P, x, LibPETSc.NORM_2) / n
end
function scale_free(mask)                                               # 1e19 where the mask is 1, 1 where it is 0
    v = LibPETSc.VecDuplicate(P, mask); LibPETSc.VecCopy(P, mask, v); LibPETSc.VecScale(P, v, 1e19); LibPETSc.VecShift(P, v, 1.0)
    return v
end
const FAILED = Ref(false)
report(ok, text) = (FAILED[] |= !ok; println("RESULT ", ok ? "OK   " : "FAIL ", text))

function main()
    PETSc.initialize(P)
    register_cudss() || error("csrc/libmandyoc_cudss.so was not built (csrc/build.jl)")
    box = (; Nx = 41, Nz = 25, Lx = 300e3, domain_depth = 150e3)
    open_base = (; velocity_bc_bottom_normal = false, winkler_foundation = true, winkler_delta_rho = 300.0)
    stretch(n, L) = [L * (i / (n - 1))^1.3 for i in 0:n-1]
    R = 6371e3; annulus = (; geometry = :annulus, outer_radius = R, domain_depth = 2890e3, Nx = 49, Nz = 13)
    cases = [("closed box", box), ("no slip", (; box..., velocity_bc_top_tangential = true, velocity_bc_bottom_tangential = true)),
        ("periodic", (; box..., periodic_boundary = true, velocity_bc_bottom_tangential = true)),
        ("Winkler", (; box..., open_base..., velocity_bc_bottom_tangential = true)),
        ("refined", (; box..., x_nodes = stretch(41, 300e3), z_nodes = stretch(25, 150e3) .- 150e3)),
        ("annulus, full ring", (; annulus..., Lx = 2pi * R, periodic_boundary = true)), ("annulus, segment", (; annulus..., Lx = 0.5pi * R)),
        ("3D", (; dimensions = 3, Nx = 9, Ny = 6, Nz = 7, Lx = 300e3, Ly = 100e3, domain_depth = 150e3))]
    for matrix_free in (MOCK ? (false,) : (false, true)), (name, k) in cases
        MATRIX_FREE[] = matrix_free
        m = ModelParameters(; k...); three = m.dimensions == 3
        dv, dT = three ? (create_velocity_mesh3d(m), create_thermal_mesh3d(m)) : (create_velocity_mesh(m), create_thermal_mesh(m))
        vector(da, f, dof) = (v = LibPETSc.DMCreateGlobalVector(P, da);
            three ? fill_field3!(v, da, f, dof) : fill_field!(v, da, (i, k) -> (value = f(i, 0, k); dof == 1 ? value : (value[1], value[3])), dof))
        zero3(i, j, k) = (0.0, 0.0, 0.0)
        V, p = vector(dv, zero3, three ? 3 : 2), vector(dv, zero3, three ? 3 : 2)
        s = three ? StokesSolver3D(m, dv, dT, V) : StokesSolver(m, dv, dT, V)
        period = m.periodic_boundary ? m.Nx - 1 : m.Nx
        eta(seed) = vector(dT, (i, j, k) -> 1e19 * 10.0^(mod(7mod(i, period) + 3j + 5k + seed, 5)), 1)
        drho = vector(dT, (i, j, k) -> -10.0 * (3300.0 - 40k + 25cospi(2i / (m.Nx - 1))), 1)
        assemble!(e) = (three ? assemble_velocity3! : assemble_velocity!)(s, V, p, e, drho, DT)
        b = vector(dv, (i, j, k) -> 1e-9 .* (sin(1.0i + 2j + 3k), cos(2.0i - j + k), sin(0.5i * (j + 1) - k)), three ? 3 : 2)
        LibPETSc.VecPointwiseMult(P, b, b, scale_free(s.velocity_bc_mask))    # forces on the free rows, velocities on the fixed ones
        ksp, reference = direct_ksp(CUDSS_SOLVER), direct_ksp("mumps")
        worst, apart = 0.0, 0.0
        for seed in 0:2
            assemble!(eta(seed)); K = s.velocity_stiffness_matrix
            r, x = residual(ksp, K, b); _, y = residual(reference, K, b)
            worst = max(worst, r); apart = max(apart, difference(x, y))
        end
        report(worst < 1e-14 && apart < 1e-7, @sprintf("%s%s: backward error %.2g, against MUMPS %.2g", name, matrix_free ? ", matrix-free" : "", worst, apart))
        name == "closed box" || continue
        # a large negative term on one diagonal: not positive definite, so LU takes the place of Cholesky
        K = s.velocity_stiffness_matrix
        row = PInt[2 * (20 + 12m.Nx)]
        LibPETSc.MatSetValues(P, K, PInt(1), row, PInt(1), row, [-1e24], LibPETSc.ADD_VALUES); finish_matrix(K)
        # the product of the matrix-free K comes from the element matrices, without this term: the copy multiplies the stored entries
        r, x = residual(ksp, K, b; product = LibPETSc.MatDuplicate(P, K, LibPETSc.MAT_COPY_VALUES))
        report(r < 1e-14, @sprintf("block that is not positive definite%s: backward error %.2g", matrix_free ? " (stored entries of the matrix-free K)" : "", r))
        # temperature: advection makes the matrix not symmetric
        T = vector(dT, (i, j, k) -> 1300.0 * (1 - k / (m.Nz - 1)), 1)
        t = ThermalSolver(m, dT, dv, T); u = vector(dv, (i, j, k) -> 1e-9 .* (sin(0.3i) * cos(0.2k), 0.0, cos(0.3i)), 2)
        kappa = vector(dT, (i, j, k) -> 1e-6, 1); global_to_local(dT, kappa, t.local_thermal_diffusivity_field)
        global_to_local(dT, T, t.local_temperature); assemble_lhs!(t, u, 1e6 * 3.156e7)
        r, x = residual(direct_ksp(CUDSS_SOLVER), t.thermal_matrix_lhs, T); _, y = residual(direct_ksp("mumps"), t.thermal_matrix_lhs, T)
        report(r < 1e-14, @sprintf("temperature (LU): backward error %.2g, against MUMPS %.2g", r, difference(x, y)))
    end
    PETSc.finalize(P)
end
main()
exit(FAILED[] ? 1 : 0)
