# julia --project=. test/test_matrix_free.jl   (needs a CUDA PETSc and csrc/libmandyoc_gpu.so; 1 rank)
# -matrix_free against the assembled matrix: K x with an arbitrary x, and K itself (its values on the CPU), with viscosity
# contrasts, with and without the FSSA and the Winkler foundation, and fixed and free boundaries
include("../src/particle_swarm.jl"); include("../src/thermal.jl"); include("../src/thermal3d.jl")
include("../src/stokes.jl"); include("../src/stokes3d.jl")
using Printf
DM_VEC_TYPE[] = "cuda"; use_host_arrays!()
const DT = 1e4 * 3.156e7

function product(m, matrix_free)
    MATRIX_FREE[] = matrix_free
    dv, dT = create_velocity_mesh3d(m), create_thermal_mesh3d(m)
    field(f) = fill_field3!(LibPETSc.DMCreateGlobalVector(P, dT), dT, f)
    zero3() = fill_field3!(LibPETSc.DMCreateGlobalVector(P, dv), dv, (i, j, k) -> (0.0, 0.0, 0.0), 3)
    V, p, y = zero3(), zero3(), zero3()
    s = StokesSolver3D(m, dv, dT, V)
    eta = field((i, j, k) -> 1e20 * 10.0^(mod(7i + 3j + 5k, 5)))
    drho = field((i, j, k) -> -10.0 * (3300.0 - 40k + 25cospi(2i / (m.Nx - 1))))
    assemble_velocity3!(s, V, p, eta, drho, DT)
    x = fill_field3!(LibPETSc.DMCreateGlobalVector(P, dv), dv, (i, j, k) -> (sin(1.0i + 2j + 3k), cos(2.0i - j + k), sin(0.5i * j - k)), 3)
    LibPETSc.MatMult(P, s.velocity_stiffness_matrix, x, y)
    values = Float64[]
    r = Ref{Ptr{Float64}}(C_NULL)
    ccall(dlsym_petsc(:MatSeqAIJGetArray), Cint, (Ptr{Cvoid}, Ptr{Ptr{Float64}}), s.velocity_stiffness_matrix.ptr, r)
    append!(values, unsafe_wrap(Array, r[], 9 * (3m.Nx - 2) * (3m.Ny - 2) * (3m.Nz - 2)))
    ccall(dlsym_petsc(:MatSeqAIJRestoreArray), Cint, (Ptr{Cvoid}, Ptr{Ptr{Float64}}), s.velocity_stiffness_matrix.ptr, r)
    MATRIX_FREE[] = false
    return PETSc.with_local_array!(copy, y; write = false), values
end

function main()
    PETSc.initialize(P)
    for (fssa, winkler) in ((false, false), (true, false), (true, true))
        m = ModelParameters(; dimensions = 3, Nx = 13, Ny = 6, Nz = 9, Lx = 300e3, Ly = 100e3, domain_depth = 150e3,
            free_surface_stabilization = fssa, velocity_bc_bottom_normal = !winkler, velocity_bc_bottom_tangential = winkler,
            winkler_foundation = winkler, winkler_delta_rho = 300.0)
        (ya, ka), (yb, kb) = product(m, false), product(m, true)
        ey, ek = maximum(abs, ya .- yb) / maximum(abs, ya), maximum(abs, ka .- kb) / maximum(abs, ka)
        println("RESULT ", ey < 1e-13 && ek < 1e-13 && maximum(abs, ya) > 0 ? "OK   " : "FAIL ",
            @sprintf("matrix-free against the assembled matrix (FSSA %s, Winkler %s): product %.2g, values %.2g", fssa, winkler, ey, ek))
    end
    PETSc.finalize(P)
end
main()
