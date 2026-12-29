# Matrix-free product of the velocity matrix on the GPU (csrc/matrix_free.cu), in 2D and 3D, closed or
# periodic, box or annulus, with any number of ranks. Included by stokes.jl. It is the default on
# the GPU (choose_matrix_free!): -no_matrix_free stores K.
#
# K stays in the memory of the host, for the setup of the GAMG or the factorization of cuDSS, and MatMult(K, x, y) runs on the GPU with the element
# matrices: the same operator, without its 18 (2D) or 81 (3D) entries per row on the GPU. The matrix products of the GAMG
# must run on the CPU (MATRIX_FREE_OPTIONS), or PETSc copies K to the GPU.
#
# Each node gathers its (up to 4 or 8) elements, on the GPU and in the values of K, so there are no write conflicts.
# The elements are those that touch an owned node: also elements of the neighbour ranks, whose fields are in the ghosts.
using Libdl

# ---- library of the CUDA kernels (built by csrc/build.jl) -------------------------------------------------------------
const GPU_LIBRARY = Ref(joinpath(@__DIR__, "..", "csrc", "libmandyoc_gpu.so"))   # the tests replace it (test/mock)
const GPU_HANDLE = Ref{Ptr{Cvoid}}(C_NULL)
function dlsym_gpu(s)
    GPU_HANDLE[] == C_NULL && (GPU_HANDLE[] = Libdl.dlopen(GPU_LIBRARY[]))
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

# ---- mesh of the operator ---------------------------------------------------------------------------------------------
const MATRIX_FREE = Ref(false)
# The matrix products of the GAMG must run on the CPU, or PETSc copies K to the GPU.
const MATRIX_FREE_OPTIONS = ("-matptap_backend_cpu", "-matmatmult_backend_cpu", "-mattransposematmult_backend_cpu",
    "-mat_product_algorithm_backend_cpu", ("-veloc_pc_gamg_square_$(i)_mat_product_algorithm_backend_cpu" for i in 0:3)...)

"Value of an option in the PETSc database (command line, PETSC_OPTIONS or .petscrc), or nothing."
function petsc_option(name)
    text, set = zeros(UInt8, 256), Ref(Cint(0))                      # PetscBool: 1 or 4 bytes, depending on PETSc
    e = ccall(dlsym_petsc(:PetscOptionsGetString), Cint, (Ptr{Cvoid}, Cstring, Cstring, Ptr{UInt8}, Csize_t, Ptr{Cint}),
        C_NULL, C_NULL, name, text, length(text), set)
    e == 0 || error("PetscOptionsGetString: PETSc error $e")
    return set[] == 0 ? nothing : GC.@preserve text unsafe_string(pointer(text))
end

# ---- direct solver on the GPU (cuDSS, csrc/cudss_solver.cu) -----------------------------------------------------------
const CUDSS_LIBRARY = Ref(joinpath(@__DIR__, "..", "csrc", "libmandyoc_cudss.so"))   # the tests replace it (test/mock)
const CUDSS_SOLVER = "mandyoc_cudss"                                   # its name in PETSc
const CUDSS_REGISTERED = Ref(false)

"Adds cuDSS to the solver packages of PETSc; false if its library was not built."
function register_cudss()
    CUDSS_REGISTERED[] && return true
    isfile(CUDSS_LIBRARY[]) || return false
    petsc_check(ccall(Libdl.dlsym(Libdl.dlopen(CUDSS_LIBRARY[]), :mandyoc_register_cudss), Cint, ()))
    return CUDSS_REGISTERED[] = true
end

"""
Package of the direct solver of the velocity: cuDSS in 2D with the vectors on the GPU and one rank, if it was built; MUMPS (on the
CPU) otherwise. In 3D the factors seldom fit in the memory of a GPU, so cuDSS is only used there if the options ask for it.
"""
direct_solver_package(m, ranks) = m.dimensions == 2 && DM_VEC_TYPE[] == "cuda" && ranks == 1 && register_cudss() ? CUDSS_SOLVER : "mumps"

"Sets the direct solver of the parameters (solver = direct) in the KSP of the velocity; the options may replace it."
function set_direct_solver!(m, ksp)
    register_cudss()                                                   # also for the options
    m.use_direct_solver || return
    pc = LibPETSc.KSPGetPC(P, ksp)
    LibPETSc.PCSetType(P, pc, "lu"); LibPETSc.PCFactorSetMatSolverType(P, pc, direct_solver_package(m, MPI.Comm_size(MPI.COMM_WORLD)))
    # one substitution per solve (single_solve in stokes.jl), unless the options replace the direct solver
    petsc_option("-veloc_pc_type") in (nothing, "lu", "cholesky") && LibPETSc.KSPSetType(P, ksp, "preonly")
end

"Whether the velocity is solved with cuDSS, from the parameters and the options."
function uses_cudss(m, ranks; pc_type = petsc_option("-veloc_pc_type"), package = petsc_option("-veloc_pc_factor_mat_solver_type"))
    something(pc_type, m.use_direct_solver ? "lu" : "") == "lu" || return false
    default = m.use_direct_solver ? direct_solver_package(m, ranks) : ""
    return something(package, default) == CUDSS_SOLVER
end

"Why the velocity matrix has to be stored on the GPU, or nothing if its product can be matrix-free."
function matrix_free_obstacle(m, ranks; mat_type = petsc_option("-mat_type"), pc_type = petsc_option("-veloc_pc_type"))
    pc_type == "gamg" || uses_cudss(m, ranks; pc_type) || return "-veloc_pc_type is not gamg"      # both read K in the host
    mat_type in ("aijcusparse", ranks == 1 ? "seqaijcusparse" : "mpiaijcusparse") || return "-mat_type is not aijcusparse"
    ASSEMBLY_SETVALUES[] && return "-assembly_setvalues"
    ASSEMBLY_CPU[] && return "-assembly_cpu"
    has_kernel = isfile(GPU_LIBRARY[]) && Libdl.dlsym(Libdl.dlopen(GPU_LIBRARY[]), :mandyoc_matrix_free_operator; throw_error = false) !== nothing
    return has_kernel ? nothing : "csrc/libmandyoc_gpu.so has no matrix-free kernel (run make)"
end

"""
Sets MATRIX_FREE and the PETSc options it needs, before the matrices are created. request: true (-matrix_free), false
(-no_matrix_free) or nothing (on the GPU, matrix-free if nothing prevents it).
"""
function choose_matrix_free!(m, ranks, request, say)
    MATRIX_FREE[] = false
    uses_cudss(m, ranks) && say("velocity: direct solver on the GPU (cuDSS)")
    if DM_VEC_TYPE[] != "cuda"
        request === true && error("-matrix_free needs -dm_vec_type cuda")
        return
    end
    reason = request === false ? "-no_matrix_free" : matrix_free_obstacle(m, ranks)
    if reason !== nothing
        request === true && error("-matrix_free can not be used: $reason")
        return say("velocity matrix: stored on the GPU ($reason)")
    end
    MATRIX_FREE[] = true
    for name in MATRIX_FREE_OPTIONS
        petsc_option(name) === nothing || continue
        petsc_check(ccall(dlsym_petsc(:PetscOptionsSetValue), Cint, (Ptr{Cvoid}, Cstring, Cstring), C_NULL, name, "true"))
    end
    say("velocity matrix: applied on the GPU without being stored there (-no_matrix_free stores it)")
end

"""
Mesh seen by a rank, with the directions (x, z, -) in 2D and (x, y, z) in 3D (same layout in csrc/matrix_free.cu). The
elements are a block of ne from the element lo. With periodic_boundary the node 0 has at its left the element Nx-2, seen
as the element -2 (the ghosts -2 and -1 are the nodes Nx-2 and Nx-1), whose right node is the node 0.
"""
struct MatrixFreeGrid
    D::Cint
    periodic::Cint
    N::NTuple{3, Cint}                   # nodes of the mesh
    s::NTuple{3, Cint}; n::NTuple{3, Cint}     # owned nodes
    g::NTuple{3, Cint}; gn::NTuple{3, Cint}    # nodes with the ghosts
    lo::NTuple{3, Cint}; ne::NTuple{3, Cint}   # elements that touch an owned node
end
function MatrixFreeGrid(m, da)
    c, gc = Int.(LibPETSc.DMDAGetCorners(P, da)), Int.(LibPETSc.DMDAGetGhostCorners(P, da))
    D = m.dimensions == 3 ? 3 : 2
    N = D == 3 ? (m.Nx, m.Ny, m.Nz) : (m.Nx, m.Nz, 1)
    s, n = D == 3 ? (c[1:3], c[4:6]) : ((c[1], c[2], 0), (c[4], c[5], 1))
    g, gn = D == 3 ? (gc[1:3], gc[4:6]) : ((gc[1], gc[2], 0), (gc[4], gc[5], 1))
    lo = (s[1] == 0 && m.periodic_boundary ? -2 : max(s[1] - 1, 0), max(s[2] - 1, 0), max(s[3] - 1, 0))
    hi = ntuple(d -> d <= D ? min(s[d] + n[d] - 1, N[d] - 2) : 0, 3)
    return MatrixFreeGrid(D, m.periodic_boundary, N, s, n, g, gn, lo, max.(hi .- lo .+ 1, 1))
end
"Element with the owned node i at its left (bit 0) or right (bit 1) side in the direction d; nothing if there is none."
@inline function element_of_node(q::MatrixFreeGrid, d, i, bit)
    bit == 0 && return i <= q.N[d] - 2 ? i : nothing
    i > 0 && return i - 1
    return d == 1 && q.periodic != 0 ? -2 : nothing
end
"Neighbour of the owned node i in the direction d (step -1, 0 or 1), with the indices of the ghosts; nothing if there is none."
@inline function neighbour(q::MatrixFreeGrid, d, i, step)
    step == 0 && return i
    if d == 1 && q.periodic != 0
        return step < 0 ? (i == 0 ? -2 : i - 1) : i == q.N[1] - 2 ? Int(q.N[1]) : i + 1
    end
    return 0 <= i + step < q.N[d] ? i + step : nothing
end
@inline bits(n) = (n & 1, (n >> 1) & 1, n >> 2)
@inline stencil_index(a, b, c) = (a + 1) + 3(b + 1) + 9(c + 1) + 1       # neighbour (a, b, c), each -1, 0 or 1, to 1:27
@inline owned_node(q, r) = ((t, i) = divrem(r, Int(q.n[1])); (k, j) = divrem(t, Int(q.n[2])); (i + q.s[1], j + q.s[2], k + q.s[3]))
@inline element_position(q, e) = (e[1] - q.lo[1]) + q.ne[1] * ((e[2] - q.lo[2]) + Int(q.ne[2]) * (e[3] - q.lo[3])) + 1

mutable struct MatrixFreeOperator
    grid::MatrixFreeGrid
    # where the entries of each owned node are in the arrays of K: first entry and entries per row in the diagonal block of
    # the rank (a) and in the off-diagonal one (b), and position of each neighbour in the row (-1 - position in the block b)
    start_a::Vector{Int}; width_a::Vector{Int32}
    start_b::Vector{Int}; width_b::Vector{Int32}
    position::Matrix{Int16}
    ke::Vector{Float64}                  # element matrices of each shape, by rows
    shape::Vector{Cint}                  # shape of each element
    visc::Vector{Float64}; fssa::Vector{Float64}; spring::Vector{Float64}   # of each element
    free::Vector{Cint}                   # bit c: the component c of the owned node is free
    device::NTuple{6, Ptr{Cvoid}}        # ke, shape, free, visc, fssa, spring
end

const NO_NEIGHBOUR = typemin(Int16)

"""
Velocity matrix K with exactly the entries of the elements: DMCreateMatrix with the stencil of width 2 of the periodic mesh
would store 2.8 or 4.6 times more, all zero, which cost memory and make the aggregates of the GAMG worse. Also returns
where the entries of each node are, for the MatrixFreeOperator. It is used with and without a GPU.
"""
function element_entries_matrix(m, da)
    q = MatrixFreeGrid(m, da); D = Int(q.D)
    LibPETSc.DMSetMatrixPreallocateSkip(P, da, LibPETSc.PETSC_TRUE)
    K = LibPETSc.DMCreateMatrix(P, da)
    LibPETSc.DMSetMatrixPreallocateSkip(P, da, LibPETSc.PETSC_FALSE)
    nodes = prod(Int.(q.n))
    # node of the matrix of each node of the local mesh, ghosts included
    map_ref, index_ref = Ref{Ptr{Cvoid}}(C_NULL), Ref{Ptr{PInt}}(C_NULL)
    petsc_check(ccall(dlsym_petsc(:DMGetLocalToGlobalMapping), Cint, (Ptr{Cvoid}, Ptr{Ptr{Cvoid}}), da.ptr, map_ref))
    petsc_check(ccall(dlsym_petsc(:ISLocalToGlobalMappingGetBlockIndices), Cint, (Ptr{Cvoid}, Ptr{Ptr{PInt}}), map_ref[], index_ref))
    global_node = copy(unsafe_wrap(Array, index_ref[], prod(Int.(q.gn))))
    petsc_check(ccall(dlsym_petsc(:ISLocalToGlobalMappingRestoreBlockIndices), Cint, (Ptr{Cvoid}, Ptr{Ptr{PInt}}), map_ref[], index_ref))
    at(p) = Int(global_node[(p[1]-q.g[1])+q.gn[1]*((p[2]-q.g[2])+Int(q.gn[2])*(p[3]-q.g[3]))+1])
    first_node = at(Int.(q.s))
    start_a, start_b, width_a, width_b = zeros(Int, nodes), zeros(Int, nodes), zeros(Int32, nodes), zeros(Int32, nodes)
    position = fill(NO_NEIGHBOUR, 27, nodes)
    ia, ja = zeros(PInt, D * nodes + 1), PInt[]
    sizehint!(ja, 3^D * D^2 * nodes)
    na = nb = 0
    list = Tuple{Int, Int}[]
    for r in 0:nodes-1
        node = owned_node(q, r); empty!(list)
        copy_node = q.periodic != 0 && node[1] == q.N[1] - 1            # only its own entry and the one of the node 0
        for c in (D == 3 ? (-1:1) : (0:0)), b in -1:1, a in -1:1
            if copy_node
                (b == 0 && c == 0 && a >= 0) || continue
                push!(list, (at((node[1] + a, node[2], node[3])), stencil_index(a, 0, 0)))
            else
                p = (neighbour(q, 1, node[1], a), neighbour(q, 2, node[2], b), c == 0 ? node[3] : neighbour(q, 3, node[3], c))
                any(isnothing, p) || push!(list, (at(p), stencil_index(a, b, c)))
            end
        end
        sort!(list)
        wa = wb = 0
        for (gnode, t) in list
            if first_node <= gnode < first_node + nodes
                position[t, r+1] = wa; wa += D
            else
                position[t, r+1] = -1 - wb; wb += D
            end
        end
        start_a[r+1] = na; start_b[r+1] = nb; width_a[r+1] = wa; width_b[r+1] = wb
        na += D * wa; nb += D * wb
        for c in 1:D
            for (gnode, _) in list, d in 0:D-1; push!(ja, D * gnode + d); end
            ia[D*r+c+1] = length(ja)
        end
    end
    for f in (:MatSeqAIJSetPreallocationCSR, :MatMPIAIJSetPreallocationCSR)   # PETSc ignores the one of the other type
        petsc_check(ccall(dlsym_petsc(f), Cint, (Ptr{Cvoid}, Ptr{PInt}, Ptr{PInt}, Ptr{Float64}), K.ptr, ia, ja, C_NULL))
    end
    return K, (; grid = q, start_a, width_a, start_b, width_b, position)
end

"K, and the operator that fills it and applies it on the GPU."
function matrix_free_matrix(m, da)
    DM_VEC_TYPE[] == "cuda" && isfile(GPU_LIBRARY[]) || error("-matrix_free needs -dm_vec_type cuda and the CUDA kernels (csrc/build.jl)")
    K, entries = element_entries_matrix(m, da)
    nel = prod(Int.(entries.grid.ne))
    return K, MatrixFreeOperator(entries..., Float64[], Cint[], zeros(nel), zeros(nel), zeros(nel),
        zeros(Cint, length(entries.start_a)), ntuple(_ -> C_NULL, 6))
end
petsc_check(e) = e == 0 || error("PETSc error $e in the matrix-free operator")

"Calls f(e, position), with the Julia threads, for the elements that exist in the block of the operator."
function each_element(f, q::MatrixFreeGrid; threads = true)
    layers = collect(Iterators.product(0:q.ne[2]-1, 0:q.ne[3]-1))
    row(b, c) = for a in 0:q.ne[1]-1
        e = (a + q.lo[1], b + q.lo[2], c + q.lo[3])
        e[1] == -1 || f(e, element_position(q, e))                      # -1: between the element -2 (Nx-2) and the 0
    end
    if threads
        Threads.@threads for (b, c) in layers; row(b, c); end
    else
        for (b, c) in layers; row(b, c); end
    end
end

"""
Fills K and gives the operator to the GPU. `terms(ei, ex, e2, e3)` returns the viscosity, the FSSA term and the Winkler
spring of an element (ei: index of its fields, ghosts included; ex: index of its size), `shape(ex, e2, e3)` its shape in
`elements.table`, and `mask(c, i, j, k)` the boundary mask of a node.
"""
function matrix_free_assemble!(A::MatrixFreeOperator, K, da, elements, terms, shape, mask)
    q = A.grid; D = Int(q.D)
    size_index(e) = e[1] < 0 ? Int(q.N[1]) - 2 : Int(e[1])
    if isempty(A.shape)                                                # once: shapes and boundary mask
        table = Dict{keytype(elements.table), Cint}()
        A.shape = zeros(Cint, length(A.visc))
        each_element(q; threads = false) do e, p
            key = shape(size_index(e), Int(e[2]), Int(e[3])); el = element_at(elements, key...)
            A.shape[p] = get!(table, key) do
                append!(A.ke, vec(permutedims(el.Ke_veloc))); Cint(length(table))
            end
        end
        for r in 0:length(A.free)-1, c in 1:D
            mask(c, owned_node(q, r)...) != 0 && (A.free[r+1] |= Cint(1) << (c - 1))
        end
        A.device = map(v -> Ptr{Cvoid}(gpu_device(v)), (A.ke, A.shape, A.free, A.visc, A.fssa, A.spring))
    end
    each_element(q) do e, p
        A.visc[p], A.fssa[p], A.spring[p] = terms(Int(e[1]), size_index(e), Int(e[2]), Int(e[3]))
    end
    for (d, h) in zip(A.device[4:6], (A.visc, A.fssa, A.spring)); gpu_to_device!(Ptr{Float64}(d), h); end
    if MPI.Comm_size(MPI.COMM_WORLD) == 1
        with_matrix_array(a -> matrix_free_values!(A, Val(D), a, Float64[]), K.ptr)
    else
        a, b, columns = Ref{Ptr{Cvoid}}(C_NULL), Ref{Ptr{Cvoid}}(C_NULL), Ref{Ptr{PInt}}(C_NULL)
        petsc_check(ccall(dlsym_petsc(:MatMPIAIJGetSeqAIJ), Cint, (Ptr{Cvoid}, Ptr{Ptr{Cvoid}}, Ptr{Ptr{Cvoid}}, Ptr{Ptr{PInt}}), K.ptr, a, b, columns))
        with_matrix_array(va -> with_matrix_array(vb -> matrix_free_values!(A, Val(D), va, vb), b[]), a[])
    end
    finish_matrix(K)
    ke, element_shapes, free, visc, fssa, spring = A.device
    petsc_check(ccall(dlsym_gpu(:mandyoc_matrix_free_operator), Cint, (Ptr{Cvoid}, Ptr{Cvoid}, Ptr{MatrixFreeGrid}, Ptr{Cvoid}, Ptr{Cvoid},
        Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}), K.ptr, da.ptr, Ref(q), ke, element_shapes, free, visc, fssa, spring))
end

"Calls f with the array of the entries of a sequential matrix (in the memory of the host)."
function with_matrix_array(f, A::Ptr{Cvoid})
    nz = Ref{NTuple{10, Float64}}()                                    # MatInfo; nz_allocated and nz_used are its entries 2 and 3
    petsc_check(ccall(dlsym_petsc(:MatGetInfo), Cint, (Ptr{Cvoid}, Cint, Ptr{Cvoid}), A, 1, nz))    # MAT_LOCAL
    p = Ref{Ptr{Float64}}(C_NULL)
    petsc_check(ccall(dlsym_petsc(:MatSeqAIJGetArray), Cint, (Ptr{Cvoid}, Ptr{Ptr{Float64}}), A, p))
    try
        return f(p[] == C_NULL ? Float64[] : unsafe_wrap(Array, p[], Int(nz[][3])))
    finally
        petsc_check(ccall(dlsym_petsc(:MatSeqAIJRestoreArray), Cint, (Ptr{Cvoid}, Ptr{Ptr{Float64}}), A, p))
    end
end

"Values of K, written directly in its arrays (a: diagonal block of the rank, b: off-diagonal one) with the Julia threads."
function matrix_free_values!(A::MatrixFreeOperator, ::Val{D}, a, b) where {D}
    q, ke, pos = A.grid, A.ke, A.position
    length(a) == A.start_a[end] + D * A.width_a[end] && length(b) == A.start_b[end] + D * A.width_b[end] ||
        error("the matrix-free operator and K do not have the same entries")
    NE = D << D
    Threads.@threads for r in 1:length(A.free)
        @inbounds begin
            node = owned_node(q, r - 1); free = A.free[r]
            sa, wa, sb, wb = A.start_a[r], Int(A.width_a[r]), A.start_b[r], Int(A.width_b[r])
            for t in sa+1:sa+D*wa; a[t] = 0.0; end
            for t in sb+1:sb+D*wb; b[t] = 0.0; end
            center = Int(pos[stencil_index(0, 0, 0), r])
            if q.periodic != 0 && node[1] == q.N[1] - 1                # V[Nx-1] = V[0]
                other = Int(pos[stencil_index(1, 0, 0), r])
                for c in 0:D-1
                    a[sa+c*wa+center+c+1] = 1.0
                    other >= 0 ? (a[sa+c*wa+other+c+1] = -1.0) : (b[sb+c*wb-1-other+c+1] = -1.0)
                end
                continue
            end
            for n in 0:(1<<D)-1
                o = bits(n)
                e1, e2 = element_of_node(q, 1, node[1], o[1]), element_of_node(q, 2, node[2], o[2])
                e3 = D == 3 ? element_of_node(q, 3, node[3], o[3]) : 0
                (e1 === nothing || e2 === nothing || e3 === nothing) && continue
                p = element_position(q, (e1, e2, e3)); v = A.visc[p]
                matrix = NE * NE * Int(A.shape[p]) + NE * D * n
                for m in 0:(1<<D)-1
                    w = bits(m) .- o
                    t = Int(pos[stencil_index(w...), r])
                    for c in 0:D-1
                        (free >> c) & 1 == 1 || continue
                        k = matrix + NE * c + D * m
                        if t >= 0
                            for d in 1:D; a[sa+c*wa+t+d] += v * ke[k+d]; end
                        else
                            for d in 1:D; b[sb+c*wb-1-t+d] += v * ke[k+d]; end
                        end
                    end
                end
                if (free >> (D - 1)) & 1 == 1                          # vertical component
                    a[sa+(D-1)*wa+center+D] += A.fssa[p] + (n < 1 << (D - 1) ? A.spring[p] : 0.0)
                end
            end
            for c in 0:D-1                                             # 1 on the diagonal of the fixed rows
                (free >> c) & 1 == 1 || (a[sa+c*wa+center+c+1] = 1.0)
            end
        end
    end
end
