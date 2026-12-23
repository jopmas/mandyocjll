# mpiexec -n N julia --project=. test/test_matrix_free.jl      (needs a CUDA PETSc and csrc/libmandyoc_gpu.so)
# PETSC_OPTIONS="-mat_type aijcusparse -use_gpu_aware_mpi 0"
# -matrix_free against the assembled matrix, in 2D and 3D: K x with an arbitrary x (periodic copies and fixed nodes included)
# and the values of K, with viscosity contrasts, the FSSA, the Winkler foundation, refined meshes, the annulus and
# periodic_boundary.
include("../src/particle_swarm.jl"); include("../src/thermal.jl"); include("../src/thermal3d.jl")
include("../src/stokes.jl"); include("../src/stokes3d.jl")
using Printf
DM_VEC_TYPE[] = "cuda"; use_host_arrays!()
const DT = 1e4 * 3.156e7

function product(m, matrix_free)
    MATRIX_FREE[] = matrix_free
    three = m.dimensions == 3
    dv, dT = three ? (create_velocity_mesh3d(m), create_thermal_mesh3d(m)) : (create_velocity_mesh(m), create_thermal_mesh(m))
    # f(i, j, k), with j = 0 in 2D
    fill(da, f, dof) = (v = LibPETSc.DMCreateGlobalVector(P, da);
        three ? fill_field3!(v, da, f, dof) : fill_field!(v, da, (i, k) -> f(i, 0, k), dof))
    comp(f) = three ? f : (i, j, k) -> (t = f(i, j, k); (t[1], t[3]))
    vector(f) = fill(dv, comp(f), three ? 3 : 2)
    V, p, y = (vector((i, j, k) -> (0.0, 0.0, 0.0)) for _ in 1:3)
    s = three ? StokesSolver3D(m, dv, dT, V) : StokesSolver(m, dv, dT, V)
    period = m.periodic_boundary ? m.Nx - 1 : m.Nx                     # fields with the same value in the nodes 0 and Nx-1
    eta = fill(dT, (i, j, k) -> 1e20 * 10.0^(mod(7mod(i, period) + 3j + 5k, 5)), 1)
    drho = fill(dT, (i, j, k) -> -10.0 * (3300.0 - 40k + 25cospi(2i / (m.Nx - 1))), 1)
    (three ? assemble_velocity3! : assemble_velocity!)(s, V, p, eta, drho, DT)
    x = vector((i, j, k) -> (sin(1.0i + 2j + 3k), cos(2.0i - j + k), sin(0.5i * (j + 1) - k)))
    LibPETSc.MatMult(P, s.velocity_stiffness_matrix, x, y)
    MATRIX_FREE[] = false
    return y, s.velocity_stiffness_matrix, dv
end

function main()
    PETSc.initialize(P)
    np = MPI.Comm_size(MPI.COMM_WORLD); say(a...) = MPI.Comm_rank(MPI.COMM_WORLD) == 0 && (println(a...); flush(stdout))
    box2 = (; Nx = 25, Nz = 17, Lx = 300e3, domain_depth = 150e3)
    box3 = (; dimensions = 3, Nx = 13, Ny = 6, Nz = 9, Lx = 300e3, Ly = 100e3, domain_depth = 150e3)
    open_base = (; velocity_bc_bottom_normal = false, velocity_bc_bottom_tangential = true, winkler_foundation = true, winkler_delta_rho = 300.0)
    stretch(n, L) = [L * (i / (n - 1))^1.3 for i in 0:n-1]
    R2 = 6371e3; annulus = (; geometry = :annulus, outer_radius = R2, domain_depth = 2890e3, Nx = 49, Nz = 13)
    cases = Any[]
    for (name, box) in (("2D", box2), ("3D", box3)), periodic in (false, true)
        tag = periodic ? "$name periodic" : name
        base = (; box..., periodic_boundary = periodic)
        push!(cases, (tag, (; base..., free_surface_stabilization = false)), ("$tag, FSSA", (; base..., free_surface_stabilization = true)),
            ("$tag, FSSA, Winkler", (; base..., free_surface_stabilization = true, open_base...)))
    end
    refined2 = (; box2..., x_nodes = stretch(25, 300e3), z_nodes = stretch(17, 150e3) .- 150e3)
    refined3 = (; box3..., x_nodes = stretch(13, 300e3), y_nodes = stretch(6, 100e3), z_nodes = stretch(9, 150e3) .- 150e3)
    push!(cases, ("2D refined", refined2), ("3D refined", refined3), ("annulus, full ring", (; annulus..., Lx = 2pi * R2, periodic_boundary = true)),
        ("annulus, segment", (; annulus..., Lx = 0.5pi * R2)))
    for (name, k) in cases
        m = ModelParameters(; k...)
        ya, Ka, _ = product(m, false); yb, Kb, _ = product(m, true)
        ref = LibPETSc.VecNorm(P, ya, LibPETSc.NORM_INFINITY); LibPETSc.VecAXPY(P, yb, -1.0, ya)
        ey = LibPETSc.VecNorm(P, yb, LibPETSc.NORM_INFINITY) / ref
        kref = LibPETSc.MatNorm(P, Ka, LibPETSc.NORM_FROBENIUS); LibPETSc.MatAXPY(P, Kb, -1.0, Ka, LibPETSc.DIFFERENT_NONZERO_PATTERN)
        ek = LibPETSc.MatNorm(P, Kb, LibPETSc.NORM_FROBENIUS) / kref
        say("RESULT ", ey < 1e-13 && ek < 1e-13 && ref > 0 ? "OK   " : "FAIL ",
            @sprintf("np=%d matrix-free against the assembled matrix, %s: product %.2g, values %.2g", np, name, ey, ek))
    end
    PETSc.finalize(P)
end
main()
