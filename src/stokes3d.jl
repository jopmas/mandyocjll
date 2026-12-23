# 3D Stokes (DMv.cpp, DM1_v.cpp in 3D): Q1-P0 hexahedra and the Uzawa conjugate gradients of the 2D code.
# Include after stokes.jl and thermal3d.jl. The pressure of an element is in component 1 (u) of its lower left
# front node of da_Veloc, as in Mandyoc. The matrices have the 1/8 Jacobian that Mandyoc leaves out.

struct StokesElement3D
    Ke_veloc::Matrix{Float64}            # Ke_veloc for unit viscosity (24 x 24)
    VCe::Vector{Float64}                 # VCe: pressure gradient
    VfMe::Matrix{Float64}                # VfMe: body force (24 x 8)
end
function StokesElement3D(e::ElementMatrices3D)    # montaKeVeloc_general_3d, montaCeVeloc3d, montafeVeloc3d
    Ke, VCe, VfMe = zeros(24, 24), zeros(24), zeros(24, 8)
    for q in 1:27
        SN = zeros(6, 24)
        for n in 1:8
            x, y, z = e.NT_x[n, q], e.NT_y[n, q], e.NT_z[n, q]; a = 3(n - 1)
            SN[1, a+1] = x; SN[2, a+2] = y; SN[3, a+3] = z
            SN[4, a+1] = y; SN[4, a+2] = x
            SN[5, a+2] = z; SN[5, a+3] = y
            SN[6, a+1] = z; SN[6, a+3] = x
        end
        for i in 1:24, j in 1:24
            Ke[i, j] += e.gauss_weight[q] * (2 * (SN[1, i] * SN[1, j] + SN[2, i] * SN[2, j] + SN[3, i] * SN[3, j]) +
                SN[4, i] * SN[4, j] + SN[5, i] * SN[5, j] + SN[6, i] * SN[6, j])
        end
        for n in 1:8
            a = 3(n - 1)
            VCe[a+1] -= e.gauss_weight[q] * e.NT_x[n, q]; VCe[a+2] -= e.gauss_weight[q] * e.NT_y[n, q]
            VCe[a+3] -= e.gauss_weight[q] * e.NT_z[n, q]
            for j in 1:8; VfMe[a+3, j] += e.gauss_weight[q] * e.NT[n, q] * e.NT[j, q]; end
        end
    end
    return StokesElement3D(Ke, VCe, VfMe)
end

mutable struct StokesSolver3D{D, V, M, K}
    m::ModelParameters
    element::ElementSizes{StokesElement3D, 3}      # matrices of each element size (thermal.jl)
    da_Veloc::D
    da_Thermal::D
    velocity_stiffness_matrix::M         # VA
    pressure_gradient_matrix::M          # VG
    velocity_ksp::K                      # V_ksp
    velocity_rhs_pressure::V             # Vf_P
    velocity_bc_values::V                # Veloc_0
    velocity_bc_mask::V                  # Veloc_Cond (1 = free, 0 = fixed)
    uzawa_preconditioner::V              # Precon
    rk_vec::V; rk_vec2::V; sk_vec::V; gs_vec::V; uk_vec::V; zk_vec::V; zk_vec2::V
    local_velocity::V
    local_velocity_bc_mask::V
    local_pressure_rhs::V
    local_pressure::V
    local_uzawa_preconditioner::V
    local_viscosity_factor::V
    local_density_variation::V
    local_fssa_density_variation::V
    coo_values::Vector{Float64}          # values of the COO assembly (empty: pattern not set yet)
    gpu::Any                             # GPUAssembly3 with the CUDA kernels (nothing: values made on the CPU)
    uzawa_iterations::Int
    uzawa_residual::Float64              # denok
    # >>> WINKLER (stokes.jl)
    winkler_displacement::Vector{Float64}  # h of each basal node (index i + j*Nx + 1, m, up), the same on all ranks
    winkler_reference_pressure::Float64    # p0 = total weight / (Lx*Ly) (Pa); NaN until the first assembly
    # <<< WINKLER
end

"""
Boundary mask of the parameters (create_veloc in 3D): normal and tangential (both components) per face. As in the
C++ code, `back` is y = 0 and `front` is y = Ly for the velocity (the opposite of the temperature).
"""
function default_velocity_mask3(m)
    return function (i, j, k)
        u = v = w = false
        if !m.periodic_boundary
            i == 0 && (u |= m.velocity_bc_left_normal; m.velocity_bc_left_tangential && (v = w = true))
            i == m.Nx - 1 && (u |= m.velocity_bc_right_normal; m.velocity_bc_right_tangential && (v = w = true))
        end
        j == 0 && (v |= m.velocity_bc_back_normal; m.velocity_bc_back_tangential && (u = w = true))
        j == m.Ny - 1 && (v |= m.velocity_bc_front_normal; m.velocity_bc_front_tangential && (u = w = true))
        k == 0 && (w |= m.velocity_bc_bottom_normal; m.velocity_bc_bottom_tangential && (u = v = true))
        k == m.Nz - 1 && (w |= m.velocity_bc_top_normal; m.velocity_bc_top_tangential && (u = v = true))
        (Float64(!u), Float64(!v), Float64(!w))
    end
end

"mask = (i, j, k) -> (u, v, w) replaces the boundary conditions of the parameters."
function StokesSolver3D(m, da_Veloc, da_Thermal, velocity; mask = nothing)
    gv() = LibPETSc.DMCreateGlobalVector(P, da_Veloc); lv() = LibPETSc.DMCreateLocalVector(P, da_Veloc)
    lt() = LibPETSc.DMCreateLocalVector(P, da_Thermal)
    LibPETSc.DMSetMatType(P, da_Veloc, "aij")
    velocity_bc_mask = fill_field3!(gv(), da_Veloc, mask === nothing ? default_velocity_mask3(m) : mask, 3)
    velocity_bc_values = gv()
    LibPETSc.VecCopy(P, velocity, velocity_bc_values)
    ksp = LibPETSc.KSPCreate(P, MPI.COMM_WORLD)
    LibPETSc.KSPSetOptionsPrefix(P, ksp, "veloc_")
    if m.use_direct_solver
        pc = LibPETSc.KSPGetPC(P, ksp)
        LibPETSc.PCSetType(P, pc, "lu"); LibPETSc.PCFactorSetMatSolverType(P, pc, "mumps")
    end
    element = ElementSizes{StokesElement3D, 3}((dx, dy, dz) -> StokesElement3D(ElementMatrices3D(m, dx, dy, dz)))
    G = gradient_matrix3(m, da_Veloc, element)                       # before K: its full pattern is freed first
    s = StokesSolver3D(m, element, da_Veloc, da_Thermal,
        LibPETSc.DMCreateMatrix(P, da_Veloc), G, ksp,
        gv(), velocity_bc_values, velocity_bc_mask, gv(), gv(), gv(), gv(), gv(), gv(), gv(), gv(),
        lv(), lv(), lv(), lv(), lv(), lt(), lt(), lt(), Float64[], nothing, 0, 0.0,
        zeros(winkler_basal_nodes(m)), NaN)                          # WINKLER: h and p0
    global_to_local(da_Veloc, velocity_bc_mask, s.local_velocity_bc_mask)
    m.winkler_foundation && check_winkler(m, da_Veloc, velocity_bc_mask)   # WINKLER
    return s
end

function local_row3v(da)
    gx, gy, gz, gm, gn, _ = Int.(LibPETSc.DMDAGetGhostCorners(P, da))
    return (i, j, k, c) -> 3((i - gx) + (j - gy) * gm + (k - gz) * gm * gn) + c
end

"""
Pressure gradient matrix. DMCreateMatrix stores the 81 entries per row of the velocity stencil, and G has at most 8: the
zeros are removed, or G would take as much memory as K, on the CPU and on the GPU.
"""
function gradient_matrix3(m, da_Veloc, element)
    full, row = LibPETSc.DMCreateMatrix(P, da_Veloc), local_row3v(da_Veloc)
    rows, col = zeros(PInt, 24), zeros(PInt, 1)
    xs, ys, zs = element_ranges3(m, da_Veloc)
    for ek in zs, ej in ys, ei in xs
        for (n, (i, j, k)) in enumerate(equation_nodes3(m, ei, ej, ek)), c in 0:2; rows[3(n-1)+c+1] = row(i, j, k, c); end
        col[1] = row(ei, ej, ek, 0)
        el = element_at(element, element_dx(m, ei), element_dy(m, ej), element_dz(m, ek))
        LibPETSc.MatSetValuesLocal(P, full, PInt(24), rows, PInt(1), col, el.VCe, LibPETSc.ADD_VALUES)
    end
    finish_matrix(full)
    LibPETSc.MatEliminateZeros(P, full, LibPETSc.PETSC_FALSE)
    G = LibPETSc.MatDuplicate(P, full, LibPETSc.MAT_COPY_VALUES)     # only the entries in use are allocated
    LibPETSc.MatDestroy(P, full)
    return G
end

"""
FSSA term in 3D: theta*dt*d(dRho)/dz*w with nodal integration (dx*dy*dz/8 per node). In the C++ code the term is
overwritten before it is used, so the 3D FSSA has no effect (bug 29): with fssa_legacy = True there is no term.
"""
function fssa_term3(m, d, dt, dx, dy)
    m.fssa_legacy && return 0.0
    jump = (d[5] + d[6] + d[7] + d[8] - d[1] - d[2] - d[3] - d[4]) / 4
    return m.fssa_theta * dt * jump * dx * dy / 8
end

# >>> WINKLER: the same terms for every assembly of the 3D matrix (COO on the CPU, CUDA kernel and MatSetValuesLocal)
"Implicit part of the spring on the w of each of the four basal nodes (1 to 4) of an element of the first layer; 0 in the others."
winkler_spring3(m, ek, dt, dx, dy) =
    m.winkler_foundation && ek == 0 ? m.winkler_theta * m.winkler_delta_rho * m.gravity_acceleration * dt * dx * dy / 4 : 0.0
"p0 minus the spring force of the displacement already accumulated, on the basal node (i, j) of an element (node 0 for i = Nx)."
winkler_force3(s, i, j, dx, dy) = dx * dy / 4 * (s.winkler_reference_pressure -
    s.m.winkler_delta_rho * s.m.gravity_acceleration * s.winkler_displacement[winkler_index(s.m, i, j)])
"p0 once, from the dRho of the first assembly."
function set_winkler_pressure3!(s, D)
    (s.m.winkler_foundation && isnan(s.winkler_reference_pressure)) || return
    s.winkler_reference_pressure = winkler_reference_pressure3(s.m, D, element_ranges3(s.m, s.da_Veloc)...)
    report_winkler_p0(s.winkler_reference_pressure, "(Lx*Ly)")
end
# <<< WINKLER

"""
COO pattern of the velocity matrix (once): first the diagonal of each owned equation (and the -1 of the periodic
copy), then the 24 x 24 block of each element, row by row, in the order of `element_list3`. The values follow the
same order in `s.coo_values`; MatSetValuesCOO adds the repeated entries.
"""
function set_coo_pattern3!(s)
    m, A, row = s.m, s.velocity_stiffness_matrix, local_row3v(s.da_Veloc)
    sx, sy, sz, mx, my, mz = Int.(LibPETSc.DMDAGetCorners(P, s.da_Veloc))
    I, J = PInt[], PInt[]
    for k in sz:sz+mz-1, j in sy:sy+my-1, i in sx:sx+mx-1, n in 0:2
        r = row(i, j, k, n)
        push!(I, r); push!(J, r)
        periodic_copy(m, i) && (push!(I, r); push!(J, row(m.Nx, j, k, n)))
    end
    ndiag, elements = length(I), element_list3(s)
    resize!(I, ndiag + 576length(elements)); resize!(J, length(I))
    rows = zeros(PInt, 24)
    for (q, (ei, ej, ek)) in enumerate(elements)
        for (n, (i, j, k)) in enumerate(equation_nodes3(m, ei, ej, ek)), c in 1:3; rows[3(n-1)+c] = row(i, j, k, c - 1); end
        o = ndiag + 576(q - 1)
        for a in 1:24, b in 1:24; I[o+24(a-1)+b] = rows[a]; J[o+24(a-1)+b] = rows[b]; end
    end
    LibPETSc.MatSetPreallocationCOOLocal(P, A, Int64(length(I)), I, J)
    s.coo_values = zeros(length(I))
    return s
end
element_list3(s) = vec(collect(Iterators.product(element_ranges3(s.m, s.da_Veloc)...)))   # x fastest, then y, z

"Element matrices of every element size in use, made before the threads read the table."
function element_table3!(s)
    xs, ys, zs = element_ranges3(s.m, s.da_Veloc)
    for k in zs, j in ys, i in xs; element_at(s.element, element_dx(s.m, i), element_dy(s.m, j), element_dz(s.m, k)); end
end

"Values of the element blocks in s.coo_values, in parallel with the Julia threads (`julia -t N`)."
function coo_element_values3!(s, C, visc, D0, dt, ndiag)
    m, vals, elements = s.m, s.coo_values, element_list3(s)
    element_table3!(s)
    chunks = collect(Iterators.partition(eachindex(elements), cld(length(elements), 4Threads.nthreads())))
    Threads.@threads for ch in chunks
        free = zeros(Bool, 24)
        for q in ch
            ei, ej, ek = elements[q]
            dx, dy = element_dx(m, ei), element_dy(m, ej)
            el = s.element.table[(dx, dy, element_dz(m, ek))]
            v = visc[ei, ej, ek]
            x = m.free_surface_stabilization ? fssa_term3(m, ntuple(n -> D0[element_nodes3(ei, ej, ek)[n]...], 8), dt, dx, dy) : 0.0
            k_spring = winkler_spring3(m, ek, dt, dx, dy)            # WINKLER
            for (n, (i, j, k)) in enumerate(equation_nodes3(m, ei, ej, ek)), c in 1:3; free[3(n-1)+c] = C[c, i, j, k] != 0; end
            o = ndiag + 576(q - 1)
            for a in 1:24
                if free[a]
                    for b in 1:24; vals[o+24(a-1)+b] = v * el.Ke_veloc[a, b]; end
                    a % 3 == 0 && (vals[o+25a-24] += x + (a <= 12 ? k_spring : 0.0))   # Ke[3n, 3n] += fssa (+ Winkler, n <= 4)
                else
                    for b in 1:24; vals[o+24(a-1)+b] = 0.0; end
                end
            end
        end
    end
end

# -assembly_setvalues (set in run_scenario): 3D velocity matrix by MatSetValuesLocal, element by element (as before the
# COO assembly); for comparisons
const ASSEMBLY_SETVALUES = Ref(false)
# -assembly_cpu (set in run_scenario): with -dm_vec_type cuda, make the COO values on the CPU anyway (for comparisons)
const ASSEMBLY_CPU = Ref(false)

# ---- element blocks on the GPU (csrc/gpu_kernels.cu, built by csrc/build.jl) ----------------------------------------
const GPU_LIBRARY = joinpath(@__DIR__, "..", "csrc", "libmandyoc_gpu.so")
const GPU_HANDLE = Ref{Ptr{Cvoid}}(C_NULL)
function dlsym_gpu(s)
    GPU_HANDLE[] == C_NULL && (GPU_HANDLE[] = Libdl.dlopen(GPU_LIBRARY))
    Libdl.dlsym(GPU_HANDLE[], s)
end
gpu_check(e, what) = e == 0 || error("CUDA error $e in $what")
function gpu_alloc(T, n)
    p = Ref{Ptr{Cvoid}}(C_NULL)
    gpu_check(ccall(dlsym_gpu(:mandyoc_gpu_alloc), Cint, (Ptr{Ptr{Cvoid}}, Csize_t), p, max(n, 1) * sizeof(T)), "cudaMalloc")
    return Ptr{T}(p[])
end
gpu_to_device!(d::Ptr{T}, h::Vector{T}) where {T} =
    gpu_check(ccall(dlsym_gpu(:mandyoc_gpu_to_device), Cint, (Ptr{T}, Ptr{T}, Csize_t), d, h, sizeof(h)), "cudaMemcpy")
gpu_device(v::Vector{T}) where {T} = (d = gpu_alloc(T, length(v)); gpu_to_device!(d, v); d)

"With -dm_vec_type cuda and the CUDA kernels built, the element blocks of the 3D velocity matrix are made on the GPU."
use_gpu_assembly() = DM_VEC_TYPE[] == "cuda" && !ASSEMBLY_SETVALUES[] && !ASSEMBLY_CPU[] && isfile(GPU_LIBRARY)

# ---- matrix-free product on the GPU (csrc/matrix_free.cu) -----------------------------------------------------------
# With -dm_vec_type cuda and 1 rank, K stays on the CPU (for the GAMG setup) and MatMult(K, x, y) runs on the GPU with
# the element matrices. Same operator, without the 81 entries per row on the GPU. It is the default where it works
# (choose_matrix_free!, called by run_scenario); -no_matrix_free stores K, -matrix_free stops the run where it does not work.
const MATRIX_FREE = Ref(false)
# The matrix products of the GAMG must run on the CPU, or PETSc copies K to the GPU.
const MATRIX_FREE_OPTIONS = ("-matptap_backend_cpu", "-matmatmult_backend_cpu", "-mattransposematmult_backend_cpu",
    "-mat_product_algorithm_backend_cpu", "-veloc_pc_gamg_square_0_mat_product_algorithm_backend_cpu")

"Value of an option in the PETSc database (command line, PETSC_OPTIONS or .petscrc), or nothing."
function petsc_option(name)
    text, set = zeros(UInt8, 256), Ref(Cint(0))                      # PetscBool: 1 or 4 bytes, depending on PETSc
    e = ccall(dlsym_petsc(:PetscOptionsGetString), Cint, (Ptr{Cvoid}, Cstring, Cstring, Ptr{UInt8}, Csize_t, Ptr{Cint}),
        C_NULL, C_NULL, name, text, length(text), set)
    e == 0 || error("PetscOptionsGetString: PETSc error $e")
    return set[] == 0 ? nothing : GC.@preserve text unsafe_string(pointer(text))
end

"Why the 3D velocity matrix has to be stored on the GPU, or nothing if its product can be matrix-free."
function matrix_free_obstacle(m, ranks; mat_type = petsc_option("-mat_type"), pc_type = petsc_option("-veloc_pc_type"))
    ranks == 1 || return "more than one rank"
    m.periodic_boundary && return "periodic boundary"
    pc_type == "gamg" || return "-veloc_pc_type is not gamg"
    mat_type in ("aijcusparse", "seqaijcusparse") || return "-mat_type is not aijcusparse"
    ASSEMBLY_SETVALUES[] && return "-assembly_setvalues"
    ASSEMBLY_CPU[] && return "-assembly_cpu"
    has_kernel = isfile(GPU_LIBRARY) && Libdl.dlsym(Libdl.dlopen(GPU_LIBRARY), :mandyoc_matrix_free_set; throw_error = false) !== nothing
    return has_kernel ? nothing : "csrc/libmandyoc_gpu.so has no matrix-free kernel (run make)"
end

"""
Sets MATRIX_FREE and the PETSc options it needs, before the matrices are created. request: true (-matrix_free), false
(-no_matrix_free) or nothing (matrix-free in 3D on the GPU, if nothing prevents it).
"""
function choose_matrix_free!(m, ranks, request, say)
    MATRIX_FREE[] = false
    on_gpu = m.dimensions == 3 && DM_VEC_TYPE[] == "cuda"
    request === true && !on_gpu && error("-matrix_free needs a 3D model and -dm_vec_type cuda")
    on_gpu || return
    reason = request === false ? "-no_matrix_free" : matrix_free_obstacle(m, ranks)
    if reason !== nothing
        request === true && error("-matrix_free can not be used: $reason")
        return say("3D velocity matrix: stored on the GPU ($reason)")
    end
    MATRIX_FREE[] = true
    for name in MATRIX_FREE_OPTIONS
        petsc_option(name) === nothing || continue
        e = ccall(dlsym_petsc(:PetscOptionsSetValue), Cint, (Ptr{Cvoid}, Cstring, Cstring), C_NULL, name, "true")
        e == 0 || error("PetscOptionsSetValue: PETSc error $e")
    end
    say("3D velocity matrix: applied on the GPU without being stored there (-no_matrix_free stores it)")
end

"Device arrays of the matrix-free product."
struct MatrixFree3
    ke::Ptr{Float64}; size::Ptr{Cint}; free::Ptr{Cuint}; visc::Ptr{Float64}; fssa::Ptr{Float64}
    spring::Ptr{Float64}                 # Winkler spring of each element (0 above the first layer)
    visc_host::Vector{Float64}; fssa_host::Vector{Float64}; spring_host::Vector{Float64}
end

function MatrixFree3(s, C)
    m, elements = s.m, element_list3(s)
    element_table3!(s)
    sizes = collect(keys(s.element.table)); index = Dict(k => i - 1 for (i, k) in enumerate(sizes))
    ke = reduce(vcat, (vec(permutedims(s.element.table[k].Ke_veloc)) for k in sizes))
    sizes_of = Cint[index[(element_dx(m, ei), element_dy(m, ej), element_dz(m, ek))] for (ei, ej, ek) in elements]
    free = map(elements) do (ei, ej, ek)
        f = Cuint(0)
        for (n, (i, j, k)) in enumerate(equation_nodes3(m, ei, ej, ek)), c in 1:3
            C[c, i, j, k] != 0 && (f |= Cuint(1) << (3(n - 1) + c - 1))
        end
        f
    end
    nel = length(elements)
    return MatrixFree3(gpu_device(ke), gpu_device(sizes_of), gpu_device(free), gpu_alloc(Float64, nel), gpu_alloc(Float64, nel),
        gpu_device(zeros(nel)), zeros(nel), zeros(nel), zeros(nel))
end

"""
Values of K written directly in its CSR array, with the Julia threads (1 rank, not periodic). The rows follow the
natural order of the DMDA and have all the neighbours of the node, sorted, so the position of each entry is known:
no MatSetValues and no index arrays. Elements of layers ek of the same parity do not share rows.
"""
function csr_values3!(s, C, visc, fssa, spring)
    m, A = s.m, s.velocity_stiffness_matrix
    Nx, Ny, Nz = m.Nx, m.Ny, m.Nz
    count(i, N) = 1 + (i > 0) + (i < N - 1)
    before(i, N) = i == 0 ? 0 : 3i - 1                              # neighbours of the nodes 0..i-1
    TX, TY = 3Nx - 2, 3Ny - 2
    r = Ref{Ptr{Float64}}(C_NULL)
    e = ccall(dlsym_petsc(:MatSeqAIJGetArray), Cint, (Ptr{Cvoid}, Ptr{Ptr{Float64}}), A.ptr, r)
    e == 0 || error("MatSeqAIJGetArray: PETSc error $e")
    vals = unsafe_wrap(Array, r[], 9 * TX * TY * (3Nz - 2))
    element_table3!(s)
    Threads.@threads for ch in collect(Iterators.partition(eachindex(vals), 1 << 22)); fill!(view(vals, ch), 0.0); end
    for parity in 0:1
        Threads.@threads for ek in parity:2:Nz-2
            for ej in 0:Ny-2, ei in 0:Nx-2
                q = 1 + ei + (Nx - 1) * (ej + (Ny - 1) * ek)
                Ke = s.element.table[(element_dx(m, ei), element_dy(m, ej), element_dz(m, ek))].Ke_veloc
                v = visc[ei, ej, ek]
                for n in 0:7
                    i, j, k = ei + (n & 1), ej + ((n >> 1) & 1), ek + (n >> 2)
                    cx, cy, cz = count(i, Nx), count(j, Ny), count(k, Nz)
                    first = 9 * (before(k, Nz) * TX * TY + cz * (before(j, Ny) * TX + cy * before(i, Nx)))
                    for c in 0:2
                        C[c+1, i, j, k] != 0 || continue
                        row = first + 3 * c * cx * cy * cz
                        a = 3n + c + 1
                        for b in 0:7
                            di = ei + (b & 1) - i + (i > 0); dj = ej + ((b >> 1) & 1) - j + (j > 0); dk = ek + (b >> 2) - k + (k > 0)
                            o = row + 3 * (di + cx * (dj + cy * dk))
                            for d in 1:3; vals[o+d] += v * Ke[a, 3b+d]; end
                        end
                        c == 2 && (vals[row+3*((i > 0)+cx*((j > 0)+cy*(k > 0)))+3] += fssa[q] + (n < 4 ? spring[q] : 0.0))
                    end
                end
            end
        end
    end
    for k in 0:Nz-1, j in 0:Ny-1, i in 0:Nx-1, c in 0:2             # 1 on the diagonal of the fixed rows
        C[c+1, i, j, k] == 0 || continue
        cx, cy, cz = count(i, Nx), count(j, Ny), count(k, Nz)
        row = 9 * (before(k, Nz) * TX * TY + cz * (before(j, Ny) * TX + cy * before(i, Nx))) + 3 * c * cx * cy * cz
        vals[row+3*((i > 0)+cx*((j > 0)+cy*(k > 0)))+c+1] = 1.0
    end
    ccall(dlsym_petsc(:MatSeqAIJRestoreArray), Cint, (Ptr{Cvoid}, Ptr{Ptr{Float64}}), A.ptr, r)
    finish_matrix(A)
end

function matrix_free_assemble3!(s, C, visc, D0, dt)
    m, elements = s.m, element_list3(s)
    (MPI.Comm_size(MPI.COMM_WORLD) == 1 && !m.periodic_boundary && DM_VEC_TYPE[] == "cuda") ||
        error("-matrix_free needs 1 rank, -dm_vec_type cuda and no periodic boundary")
    s.gpu === nothing && (s.gpu = MatrixFree3(s, C))
    g = s.gpu
    Threads.@threads for q in eachindex(elements)
        ei, ej, ek = elements[q]
        g.visc_host[q] = visc[ei, ej, ek]
        g.fssa_host[q] = m.free_surface_stabilization ?
            fssa_term3(m, ntuple(n -> D0[element_nodes3(ei, ej, ek)[n]...], 8), dt, element_dx(m, ei), element_dy(m, ej)) : 0.0
        g.spring_host[q] = winkler_spring3(m, ek, dt, element_dx(m, ei), element_dy(m, ej))
    end
    gpu_to_device!(g.visc, g.visc_host); gpu_to_device!(g.fssa, g.fssa_host)
    m.winkler_foundation && gpu_to_device!(g.spring, g.spring_host)
    csr_values3!(s, C, visc, g.fssa_host, g.spring_host)
    e = ccall(dlsym_gpu(:mandyoc_matrix_free_set), Cint, (Ptr{Cvoid}, Cint, Cint, Cint, Ptr{Float64}, Ptr{Cint}, Ptr{Cuint},
        Ptr{Float64}, Ptr{Float64}, Ptr{Float64}), s.velocity_stiffness_matrix.ptr, m.Nx, m.Ny, m.Nz, g.ke, g.size, g.free, g.visc, g.fssa, g.spring)
    e == 0 || error("mandyoc_matrix_free_set: PETSc error $e")
end

"Device arrays of the GPU assembly; the ones of the pattern, the element sizes and the boundary mask are set once."
struct GPUAssembly3
    vals::Ptr{Float64}                   # all the COO values: diagonal (set once), then the element blocks
    ke::Ptr{Float64}                     # Ke_veloc of each element size, row-major
    size::Ptr{Cint}                      # element size of each element (index in ke)
    free::Ptr{Cuint}                     # bit a: row a of the element is free
    visc::Ptr{Float64}; fssa::Ptr{Float64}
    spring::Ptr{Float64}                 # Winkler spring of each element (0 above the first layer)
    visc_host::Vector{Float64}; fssa_host::Vector{Float64}; spring_host::Vector{Float64}
    ndiag::Int
end

function GPUAssembly3(s, C, ndiag)
    m, elements = s.m, element_list3(s)
    element_table3!(s)
    sizes = collect(keys(s.element.table)); index = Dict(k => i - 1 for (i, k) in enumerate(sizes))
    ke = reduce(vcat, (vec(permutedims(s.element.table[k].Ke_veloc)) for k in sizes))
    sizes_of = Cint[index[(element_dx(m, ei), element_dy(m, ej), element_dz(m, ek))] for (ei, ej, ek) in elements]
    free = map(elements) do (ei, ej, ek)
        f = Cuint(0)
        for (n, (i, j, k)) in enumerate(equation_nodes3(m, ei, ej, ek)), c in 1:3
            C[c, i, j, k] != 0 && (f |= Cuint(1) << (3(n - 1) + c - 1))
        end
        f
    end
    vals = gpu_alloc(Float64, length(s.coo_values))
    gpu_to_device!(vals, s.coo_values[1:ndiag])                    # the diagonal does not change
    nel = length(elements)
    resize!(s.coo_values, ndiag)                                    # the element blocks stay on the GPU
    return GPUAssembly3(vals, gpu_device(ke), gpu_device(sizes_of), gpu_device(free), gpu_alloc(Float64, nel),
        gpu_alloc(Float64, nel), gpu_device(zeros(nel)), zeros(nel), zeros(nel), zeros(nel), ndiag)
end

function gpu_element_values3!(s, g::GPUAssembly3, visc, D0, dt)
    m, elements = s.m, element_list3(s)
    Threads.@threads for q in eachindex(elements)
        ei, ej, ek = elements[q]
        g.visc_host[q] = visc[ei, ej, ek]
        g.fssa_host[q] = m.free_surface_stabilization ?
            fssa_term3(m, ntuple(n -> D0[element_nodes3(ei, ej, ek)[n]...], 8), dt, element_dx(m, ei), element_dy(m, ej)) : 0.0
        g.spring_host[q] = winkler_spring3(m, ek, dt, element_dx(m, ei), element_dy(m, ej))
    end
    gpu_to_device!(g.visc, g.visc_host); gpu_to_device!(g.fssa, g.fssa_host)
    m.winkler_foundation && gpu_to_device!(g.spring, g.spring_host)
    gpu_check(ccall(dlsym_gpu(:mandyoc_gpu_coo_values3_spring), Cint,
        (Ptr{Float64}, Ptr{Cint}, Ptr{Cuint}, Ptr{Float64}, Ptr{Float64}, Ptr{Float64}, Ptr{Float64}, Clonglong),
        g.ke, g.size, g.free, g.visc, g.fssa, g.spring, g.vals + 8g.ndiag, length(elements)), "coo_values3")
end

"MatSetValuesCOO with the values in device memory (PETSc finds the memory type of the pointer)."
function mat_set_values_coo_device(A, vals::Ptr{Float64})
    e = ccall(dlsym_petsc(:MatSetValuesCOO), Cint, (Ptr{Cvoid}, Ptr{Float64}, LibPETSc.InsertMode), A.ptr, vals, LibPETSc.INSERT_VALUES)
    e == 0 || error("MatSetValuesCOO: PETSc error $e")
end

"""
Right-hand side and Uzawa preconditioner of the elements, with the Julia threads: the elements of the layers ek of the
same parity do not share nodes, so the even layers run in parallel, then the odd ones.
"""
function element_rhs3!(s, F, PC, Pr, C, visc, D, D0, dt)
    m = s.m
    xs, ys, zs = element_ranges3(m, s.da_Veloc)
    element_table3!(s)
    for parity in 0:1
        layers = [ek for ek in zs if (ek - first(zs)) % 2 == parity]
        Threads.@threads for ek in layers
            fe, de = zeros(24), zeros(8)
            for ej in ys, ei in xs
                nodes = element_nodes3(ei, ej, ek); eqs = equation_nodes3(m, ei, ej, ek)
                dx, dy = element_dx(m, ei), element_dy(m, ej); el = s.element.table[(dx, dy, element_dz(m, ek))]
                x = m.free_surface_stabilization ? fssa_term3(m, ntuple(n -> D0[nodes[n]...], 8), dt, dx, dy) : 0.0
                k_spring = winkler_spring3(m, ek, dt, dx, dy)        # WINKLER
                for n in 1:8; de[n] = D[nodes[n]...]; end
                for a in 1:24
                    PC[1, ei, ej, ek] += el.VCe[a]^2 / (visc[ei, ej, ek] * el.Ke_veloc[a, a] +
                        (a % 3 == 0 ? x + (a <= 12 ? k_spring : 0.0) : 0.0))
                    fe[a] = -el.VCe[a] * Pr[1, ei, ej, ek]
                    for b in 1:8; fe[a] += el.VfMe[a, b] * de[b]; end
                end
                if m.winkler_foundation && ek == 0                  # WINKLER
                    for n in 1:4; fe[3n] += winkler_force3(s, eqs[n][1], eqs[n][2], dx, dy); end
                end
                for n in 1:8, c in 1:3
                    C[c, eqs[n]...] != 0 && (F[c, eqs[n]...] += fe[3(n-1)+c])
                end
            end
        end
    end
end

function assemble_velocity3!(s, velocity, pressure, viscosity_factor, density_variation, dt; fssa_density_variation = density_variation)
    ASSEMBLY_SETVALUES[] && return assemble_velocity3_setvalues!(s, velocity, pressure, viscosity_factor, density_variation, dt; fssa_density_variation)
    m, A = s.m, s.velocity_stiffness_matrix
    MATRIX_FREE[] || !isempty(s.coo_values) || set_coo_pattern3!(s)
    global_to_local(s.da_Veloc, velocity, s.local_velocity)
    global_to_local(s.da_Veloc, pressure, s.local_pressure)
    global_to_local(s.da_Thermal, viscosity_factor, s.local_viscosity_factor)
    global_to_local(s.da_Thermal, density_variation, s.local_density_variation)
    global_to_local(s.da_Thermal, fssa_density_variation, s.local_fssa_density_variation)
    LibPETSc.VecZeroEntries(P, s.local_pressure_rhs); LibPETSc.VecZeroEntries(P, s.local_uzawa_preconditioner)
    vals = s.coo_values
    PETSc.with_local_array!(s.local_pressure_rhs, s.local_uzawa_preconditioner, s.local_velocity, s.local_pressure,
        s.local_velocity_bc_mask, s.local_viscosity_factor, s.local_density_variation, s.local_fssa_density_variation;
        write = (true, true, false, false, false, false, false, false)) do f, pc, v, p, c, q, d, d0
        l3(a) = local_view3(s.da_Veloc, a, 3); l1(a) = local_view3(s.da_Thermal, a)
        F, PC, V, Pr, C, visc, D, D0 = l3(f), l3(pc), l3(v), l3(p), l3(c), l1(q), l1(d), l1(d0)
        sx, sy, sz, mx, my, mz = Int.(LibPETSc.DMDAGetCorners(P, s.da_Veloc))
        t = 0
        if !MATRIX_FREE[]; for k in sz:sz+mz-1, j in sy:sy+my-1, i in sx:sx+mx-1, n in 0:2   # same order as set_coo_pattern3!
            if periodic_copy(m, i)                                  # V[Nx-1] = V[0]
                vals[t+1] = 1.0; vals[t+2] = -1.0; t += 2
            else
                vals[t+1] = 1.0 - C[n+1, i, j, k]; t += 1
            end
        end; end
        if MATRIX_FREE[]
            matrix_free_assemble3!(s, C, visc, D0, dt)
        elseif use_gpu_assembly()
            s.gpu === nothing && (s.gpu = GPUAssembly3(s, C, t))
            gpu_element_values3!(s, s.gpu, visc, D0, dt)
        else
            coo_element_values3!(s, C, visc, D0, dt, t)
        end
        set_winkler_pressure3!(s, D)                                # WINKLER
        element_rhs3!(s, F, PC, Pr, C, visc, D, D0, dt)
        for k in sz:sz+mz-1, j in sy:sy+my-1, i in sx:sx+mx-1, n in 1:3
            if periodic_copy(m, i)
                F[n, i, j, k] = 0.0
            elseif C[n, i, j, k] == 0
                F[n, i, j, k] = V[n, i, j, k]
            end
        end
    end
    if MATRIX_FREE[]                                               # already in K
    elseif s.gpu === nothing
        LibPETSc.MatSetValuesCOO(P, A, vals, LibPETSc.INSERT_VALUES)
    else
        mat_set_values_coo_device(A, s.gpu.vals)
    end
    for (l, g) in ((s.local_pressure_rhs, s.velocity_rhs_pressure), (s.local_uzawa_preconditioner, s.uzawa_preconditioner))
        LibPETSc.VecZeroEntries(P, g)
        LibPETSc.DMLocalToGlobal(P, s.da_Veloc, l, LibPETSc.ADD_VALUES, g)
    end
    LibPETSc.VecReciprocal(P, s.uzawa_preconditioner)
end

function assemble_velocity3_setvalues!(s, velocity, pressure, viscosity_factor, density_variation, dt; fssa_density_variation = density_variation)
    m, A = s.m, s.velocity_stiffness_matrix
    LibPETSc.MatZeroEntries(P, A)
    global_to_local(s.da_Veloc, velocity, s.local_velocity)
    global_to_local(s.da_Veloc, pressure, s.local_pressure)
    global_to_local(s.da_Thermal, viscosity_factor, s.local_viscosity_factor)
    global_to_local(s.da_Thermal, density_variation, s.local_density_variation)
    global_to_local(s.da_Thermal, fssa_density_variation, s.local_fssa_density_variation)
    LibPETSc.VecZeroEntries(P, s.local_pressure_rhs); LibPETSc.VecZeroEntries(P, s.local_uzawa_preconditioner)
    row = local_row3v(s.da_Veloc)
    PETSc.with_local_array!(s.local_pressure_rhs, s.local_uzawa_preconditioner, s.local_velocity, s.local_pressure,
        s.local_velocity_bc_mask, s.local_viscosity_factor, s.local_density_variation, s.local_fssa_density_variation;
        write = (true, true, false, false, false, false, false, false)) do f, pc, v, p, c, q, d, d0
        l3(a) = local_view3(s.da_Veloc, a, 3); l1(a) = local_view3(s.da_Thermal, a)
        F, PC, V, Pr, C, visc, D, D0 = l3(f), l3(pc), l3(v), l3(p), l3(c), l1(q), l1(d), l1(d0)
        sx, sy, sz, mx, my, mz = Int.(LibPETSc.DMDAGetCorners(P, s.da_Veloc))
        r, r2, one_value = PInt[0], PInt[0], [0.0]
        for k in sz:sz+mz-1, j in sy:sy+my-1, i in sx:sx+mx-1, n in 0:2
            r[1] = row(i, j, k, n)
            if periodic_copy(m, i)                                  # V[Nx-1] = V[0]
                one_value[1] = 1.0; LibPETSc.MatSetValuesLocal(P, A, PInt(1), r, PInt(1), r, one_value, LibPETSc.ADD_VALUES)
                r2[1] = row(m.Nx, j, k, n); one_value[1] = -1.0
                LibPETSc.MatSetValuesLocal(P, A, PInt(1), r, PInt(1), r2, one_value, LibPETSc.ADD_VALUES)
            else
                one_value[1] = 1.0 - C[n+1, i, j, k]
                LibPETSc.MatSetValuesLocal(P, A, PInt(1), r, PInt(1), r, one_value, LibPETSc.ADD_VALUES)
            end
        end
        Ke, values, rows, free, fe, de = zeros(24, 24), zeros(576), zeros(PInt, 24), zeros(Bool, 24), zeros(24), zeros(8)
        xs, ys, zs = element_ranges3(m, s.da_Veloc)
        set_winkler_pressure3!(s, D)                                # WINKLER
        for ek in zs, ej in ys, ei in xs
            nodes = element_nodes3(ei, ej, ek)                     # values
            eqs = equation_nodes3(m, ei, ej, ek)                    # equations
            dx, dy = element_dx(m, ei), element_dy(m, ej); el = element_at(s.element, dx, dy, element_dz(m, ek))
            Ke .= visc[ei, ej, ek] .* el.Ke_veloc
            for n in 1:8; de[n] = D[nodes[n]...]; end
            if m.free_surface_stabilization
                x = fssa_term3(m, ntuple(n -> D0[nodes[n]...], 8), dt, dx, dy)
                for n in 1:8; Ke[3n, 3n] += x; end
            end
            k_spring = winkler_spring3(m, ek, dt, dx, dy)            # WINKLER
            for n in 1:4; Ke[3n, 3n] += k_spring; end
            for n in 1:8, c in 1:3
                i, j, k = eqs[n]
                rows[3(n-1)+c] = row(i, j, k, c - 1); free[3(n-1)+c] = C[c, i, j, k] != 0
            end
            for a in 1:24, b in 1:24; values[24(a-1)+b] = free[a] ? Ke[a, b] : 0.0; end
            LibPETSc.MatSetValuesLocal(P, A, PInt(24), rows, PInt(24), rows, values, LibPETSc.ADD_VALUES)
            for a in 1:24
                PC[1, ei, ej, ek] += el.VCe[a]^2 / Ke[a, a]
                fe[a] = -el.VCe[a] * Pr[1, ei, ej, ek]
                for b in 1:8; fe[a] += el.VfMe[a, b] * de[b]; end
            end
            if m.winkler_foundation && ek == 0                      # WINKLER
                for n in 1:4; fe[3n] += winkler_force3(s, eqs[n][1], eqs[n][2], dx, dy); end
            end
            for n in 1:8, c in 1:3
                free[3(n-1)+c] && (F[c, eqs[n]...] += fe[3(n-1)+c])
            end
        end
        for k in sz:sz+mz-1, j in sy:sy+my-1, i in sx:sx+mx-1, n in 1:3
            if periodic_copy(m, i)
                F[n, i, j, k] = 0.0
            elseif C[n, i, j, k] == 0
                F[n, i, j, k] = V[n, i, j, k]
            end
        end
    end
    finish_matrix(A)
    for (l, g) in ((s.local_pressure_rhs, s.velocity_rhs_pressure), (s.local_uzawa_preconditioner, s.uzawa_preconditioner))
        LibPETSc.VecZeroEntries(P, g)
        LibPETSc.DMLocalToGlobal(P, s.da_Veloc, l, LibPETSc.ADD_VALUES, g)
    end
    LibPETSc.VecReciprocal(P, s.uzawa_preconditioner)
end

"Solves Stokes in 3D: velocity_next and pressure are updated in place (veloc_total, linear case)."
function stokes_solve!(s::StokesSolver3D, velocity_next, pressure, velocity, viscosity_factor, density_variation, dt;
    max_iterations = 400, fssa_density_variation = density_variation)
    log_stage("MontagemStokes") do
        assemble_velocity3!(s, velocity, pressure, viscosity_factor, density_variation, dt; fssa_density_variation)
    end
    # 64 = 8^2: G is 8 times larger in Mandyoc (no 1/8 Jacobian), so the tolerance has the same meaning
    log_stage(() -> uzawa!(s, velocity_next, pressure, 64.0, max_iterations), "Uzawa")
end
