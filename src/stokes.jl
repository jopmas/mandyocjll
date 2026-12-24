# 2D Stokes (DMv.cpp, DM1_v.cpp, calc_drho.cpp): Q1-P0 elements and Uzawa conjugate gradients on
# the pressure. Include after thermal.jl. The pressure of an element is stored in component 1 (u)
# of its lower left node of da_Veloc, as in Mandyoc.
# The matrices have the 1/4 Jacobian that Mandyoc leaves out; the solution is the same.

include("matrix_free.jl")

struct StokesElement
    Ke_veloc::Matrix{Float64} # Ke_veloc for unit viscosity
    VCe::Vector{Float64}     # VCe: pressure gradient
    VfMe::Matrix{Float64}    # VfMe: body force
end
# In the annulus the components are tangential (u) and radial (w), bilinear in (theta, r); the strain rate has the
# curvature terms of the polar coordinates (e_tt = du/(r dtheta) + w/r, e_rr = dw/dr, 2e_rt = dw/(r dtheta) +
# du/dr - u/r) and the divergence the term w/r. A rigid rotation (u = omega*r, w = 0) has no strain, exactly.
# The body force (dRho) is radial, along the w of each node.
function StokesElement(m, e::ElementMatrices)  # montaKeVeloc_general_2d, montaCeVeloc2d, montafeVeloc2d
    Ke, VCe, VfMe = zeros(8, 8), zeros(8), zeros(8, 4)
    for q in 1:9
        SN = zeros(3, 8); ir = e.inverse_radius[q]
        for n in 1:4
            x, z, N = e.NT_x[n, q], e.NT_z[n, q], e.NT[n, q]
            SN[1, 2n-1] = x; SN[1, 2n] = N * ir
            SN[2, 2n] = z
            SN[3, 2n-1] = z - N * ir; SN[3, 2n] = x
        end
        for i in 1:8, j in 1:8
            Ke[i, j] += e.gauss_weight[q] * (2SN[1, i] * SN[1, j] + 2SN[2, i] * SN[2, j] + SN[3, i] * SN[3, j])
        end
        for n in 1:4
            VCe[2n-1] -= e.gauss_weight[q] * e.NT_x[n, q]
            VCe[2n] -= e.gauss_weight[q] * (e.NT_z[n, q] + e.NT[n, q] * ir)
            for j in 1:4; VfMe[2n, j] += e.gauss_weight[q] * e.NT[n, q] * e.NT[j, q]; end
        end
    end
    return StokesElement(Ke, VCe, VfMe)
end

mutable struct StokesSolver{D, V, M, K}
    m::ModelParameters
    element::ElementSizes{StokesElement, 3}     # matrices of each element shape (element_shape)
    da_Veloc::D                          # da_Veloc
    da_Thermal::D                        # da_Thermal
    velocity_stiffness_matrix::M         # VA
    pressure_gradient_matrix::M          # VG
    velocity_ksp::K                      # V_ksp
    velocity_rhs_pressure::V             # Vf_P
    velocity_bc_values::V                # Veloc_0
    velocity_bc_mask::V                  # Veloc_Cond (1 = free, 0 = fixed)
    uzawa_preconditioner::V              # Precon
    rk_vec::V; rk_vec2::V; sk_vec::V; gs_vec::V; uk_vec::V; zk_vec::V; zk_vec2::V
    local_velocity::V                    # local_V
    local_velocity_bc_mask::V            # local_VC
    local_pressure_rhs::V                # local_FP
    local_pressure::V                    # local_P
    local_uzawa_preconditioner::V        # local_Precon
    local_viscosity_factor::V            # local_geoq
    local_density_variation::V           # local_dRho
    local_fssa_density_variation::V      # new: the C++ code uses dRho of the previous assembly in the FSSA
    uzawa_iterations::Int
    uzawa_residual::Float64              # denok
    # >>> WINKLER
    winkler_displacement::Vector{Float64}  # h of each node of the base (m, up), the same on all ranks
    winkler_reference_pressure::Float64    # p0 = total weight / Lx (Pa); NaN until the first assembly
    # <<< WINKLER
    matrix_free::Any                       # MatrixFreeOperator (-matrix_free), or nothing
end

"mask = (i, k) -> (u, w) replaces the boundary conditions of the parameters."
function StokesSolver(m, da_Veloc, da_Thermal, velocity; mask = nothing)   # create_veloc
    gv() = LibPETSc.DMCreateGlobalVector(P, da_Veloc); lv() = LibPETSc.DMCreateLocalVector(P, da_Veloc)
    lt() = LibPETSc.DMCreateLocalVector(P, da_Thermal)
    LibPETSc.DMSetMatType(P, da_Veloc, "aij")
    default = function (i, k)
        u = w = false
        if !m.periodic_boundary
            i == 0 && (u |= m.velocity_bc_left_normal; w |= m.velocity_bc_left_tangential)
            i == m.Nx - 1 && (u |= m.velocity_bc_right_normal; w |= m.velocity_bc_right_tangential)
        end
        k == 0 && (w |= m.velocity_bc_bottom_normal; u |= m.velocity_bc_bottom_tangential)
        k == m.Nz - 1 && (w |= m.velocity_bc_top_normal; u |= m.velocity_bc_top_tangential)
        pinned_node(m, i, k) && (u = true)                         # removes the rigid rotation (remove_net_rotation!)
        (Float64(!u), Float64(!w))
    end
    velocity_bc_mask = fill_field!(gv(), da_Veloc, mask === nothing ? default : mask, 2)
    velocity_bc_values = gv()
    LibPETSc.VecCopy(P, velocity, velocity_bc_values)
    ksp = LibPETSc.KSPCreate(P, MPI.COMM_WORLD)
    LibPETSc.KSPSetOptionsPrefix(P, ksp, "veloc_")
    set_direct_solver!(m, ksp)
    K, matrix_free = MATRIX_FREE[] ? matrix_free_matrix(m, da_Veloc) :
        (m.periodic_boundary ? first(element_entries_matrix(m, da_Veloc)) : LibPETSc.DMCreateMatrix(P, da_Veloc), nothing)
    s = StokesSolver(m, ElementSizes{StokesElement, 3}((dx, dz, zb) -> StokesElement(m, ElementMatrices(m, dx, dz, zb))), da_Veloc, da_Thermal,
        K, LibPETSc.DMCreateMatrix(P, da_Veloc), ksp,
        gv(), velocity_bc_values, velocity_bc_mask, gv(), gv(), gv(), gv(), gv(), gv(), gv(), gv(),
        lv(), lv(), lv(), lv(), lv(), lt(), lt(), lt(), 0, 0.0,
        zeros(winkler_basal_nodes(m)), NaN,                          # WINKLER: h and p0
        matrix_free)
    global_to_local(da_Veloc, velocity_bc_mask, s.local_velocity_bc_mask)
    m.winkler_foundation && check_winkler(m, da_Veloc, velocity_bc_mask)   # WINKLER
    assemble_gradient!(s)
    return s
end

local_row(da) = ((gx, gz, _, gm, _, _) = Int.(LibPETSc.DMDAGetGhostCorners(P, da)); (i, k, c) -> 2((i - gx) + (k - gz) * gm) + c)
"Finishes a matrix that has many zeros stored, and returns it only with its nonzero entries."
function without_zeros(full)
    finish_matrix(full)
    LibPETSc.MatEliminateZeros(P, full, LibPETSc.PETSC_FALSE)
    A = LibPETSc.MatDuplicate(P, full, LibPETSc.MAT_COPY_VALUES)     # only the entries in use are allocated
    LibPETSc.MatDestroy(P, full)
    return A
end
finish_matrix(A) = (LibPETSc.MatAssemblyBegin(P, A, LibPETSc.MAT_FINAL_ASSEMBLY); LibPETSc.MatAssemblyEnd(P, A, LibPETSc.MAT_FINAL_ASSEMBLY))
function element_nodes(m, ei, ek)        # nodes of the equations: Nx instead of Nx-1 at the periodic boundary
    right = m.periodic_boundary && ei == m.Nx - 2 ? m.Nx : ei + 1
    return ((ei, ek), (right, ek), (ei, ek + 1), (right, ek + 1))
end

function assemble_gradient!(s)
    G, row = s.pressure_gradient_matrix, local_row(s.da_Veloc)
    rows, col = zeros(PInt, 8), zeros(PInt, 1)
    xs, zs = element_ranges(s.m, s.da_Veloc)
    for ek in zs, ei in xs
        for (n, (i, k)) in enumerate(element_nodes(s.m, ei, ek)); rows[2n-1] = row(i, k, 0); rows[2n] = row(i, k, 1); end
        col[1] = row(ei, ek, 0)
        el = element_at(s.element, element_shape(s.m, ei, ek)...)
        LibPETSc.MatSetValuesLocal(P, G, PInt(8), rows, PInt(1), col, el.VCe, LibPETSc.ADD_VALUES)
    end
    MATRIX_FREE[] ? (s.pressure_gradient_matrix = without_zeros(G)) : finish_matrix(G)
end

# FSSA term (Kaus et al., 2010) added to the diagonal of the w entries of the element. `density_variation`
# is already the body force (-g*rho), so the force changes by theta*dt*w*d(dRho)/dz.
function fssa_term(m, d, dt, dx)
    jump = (-d[1] - d[2] + d[3] + d[4]) / 2                         # rho_mean_bottom
    consistent = m.fssa_theta * dt * jump * dx / 4                  # nodal integration: 4 nodes, 1/4 each
    # C++: theta*dt*jump*g*dx/2, in a system that is 4 times larger; the extra g is in the units of the C++ run
    # (g = 1 with nondimensionalization, bug 7), so its weight changes with the units
    g = m.gravity_acceleration * m.fssa_legacy_gravity_unit
    return m.fssa_legacy ? m.fssa_theta * dt * jump * g * dx / 2 / 4 : consistent
end

# >>> WINKLER
# Winkler foundation (Gerya 2019, sec. 7.9; Popov & Sobolev 2008, eq. 22 and C.23; Williams & Richardson 1991): the
# base is open in the normal direction and feels the pressure of an inviscid fluid below it,
#     t_z = p0 - drho*g*(h^n + theta*dt*w),    h^(n+1) = h^n + w*dt,
# with h the vertical displacement accumulated at each basal node (up), p0 the total weight divided by the area of
# the base (Lx in 2D, Lx*Ly in 3D) and drho = rho_external - rho_base. The mesh is Eulerian, so the material that
# crosses the base already carries its weight inside the box: the spring uses the contrast drho, not the full density
# of the Lagrangian formulation (that would count the weight twice and give half of the Airy compensation).
# drho = 0: open base at pressure p0. The integral on the base is lumped on the basal nodes of each element: dx/2
# each in 2D, dx*dy/4 each in 3D. The matrices here have the Jacobian, so there is no factor 4 (8 in 3D) as in the
# C++ code, whose element matrices are that much larger.
# h has one value per basal node, index i + j*Nx (+1), the same on all ranks. With periodic_boundary the node Nx of
# the equations is the node 0 and the node Nx-1 is a copy of it, so h of the node Nx-1 follows h of the node 0.

"Number of basal nodes (size of h)."
winkler_basal_nodes(m) = m.dimensions == 3 ? m.Nx * m.Ny : m.Nx
"Index (1-based) in h of the basal node (i, j) of the equations (i = Nx is the node 0 with periodic_boundary)."
winkler_index(m, i, j = 0) = mod(i, m.Nx) + j * m.Nx + 1

"Stops if the Winkler foundation cannot be used with these parameters."
function check_winkler(m, da_Veloc, velocity_bc_mask)
    is_annulus(m) && error("winkler_foundation = True is not available with geometry = annulus")   # p0 and the spring use the box
    m.velocity_bc_bottom_normal && error("winkler_foundation = True needs bot_normal_velocity = free")
    m.winkler_delta_rho >= 0 || error("winkler_delta_rho must be >= 0 (kg/m3)")
    0 <= m.winkler_theta <= 1 || error("winkler_theta must be between 0 and 1")
    # a mask of bcv_0.txt may fix the vertical velocity of a basal node, where the traction would be lost
    fixed = Ref(0)
    for_basal_nodes(m, da_Veloc, velocity_bc_mask; write = false) do a, n, q
        a[n] == 0 && (fixed[] += 1)
    end
    MPI.Allreduce(fixed[], +, MPI.COMM_WORLD) == 0 ||
        error("winkler_foundation = True: the vertical velocity of the base must be free (bcv_0.txt fixes it at some nodes)")
end

"Calls f(array, position of w, index in h) for the owned basal nodes of a global vector of da_Veloc."
function for_basal_nodes(f, m, da_Veloc, vec; write = true)
    three = m.dimensions == 3; dof = three ? 3 : 2
    c = Int.(LibPETSc.DMDAGetCorners(P, da_Veloc))
    si, sj, sk, mi, mj, mk = three ? c : (c[1], 0, c[2], c[4], 1, c[5])
    sk == 0 || return
    PETSc.with_local_array!(vec; write) do a
        for j in sj:sj+mj-1, i in si:si+mi-1
            f(a, dof * ((i - si) + (j - sj) * mi) + dof, winkler_index(m, i, j))    # k = 0 is the first layer
        end
    end
end

"Vertical velocity of the basal nodes, the same on all ranks."
function basal_vertical_velocity(m, da_Veloc, velocity)
    w = zeros(winkler_basal_nodes(m))
    for_basal_nodes((a, n, q) -> (w[q] = a[n]), m, da_Veloc, velocity; write = false)
    return MPI.Allreduce(w, +, MPI.COMM_WORLD)
end

"Sets to zero the vertical velocity of the basal nodes of `velocity` (the base is not prescribed any more)."
zero_basal_vertical_velocity!(m, da_Veloc, velocity) = (for_basal_nodes((a, n, q) -> (a[n] = 0.0), m, da_Veloc, velocity); velocity)

"After the solve of a step: h += w*dt at the basal nodes."
function update_winkler_displacement!(s, velocity_next, dt)
    s.m.winkler_foundation || return
    h = s.winkler_displacement
    h .+= basal_vertical_velocity(s.m, s.da_Veloc, velocity_next) .* dt
    MPI.Comm_rank(MPI.COMM_WORLD) == 0 && println("Winkler foundation: basal displacement h min/mean/max = ",
        minimum(h), " / ", sum(h) / length(h), " / ", maximum(h), " m")              # as in the C++ code
end

"p0 = integral of -dRho over the domain / Lx (the total weight per unit length), trapezoidal rule on the nodes."
function winkler_reference_pressure(m, D, xs, zs)
    weight = 0.0
    for ek in zs, ei in xs
        weight -= (D[ei, ek] + D[ei+1, ek] + D[ei, ek+1] + D[ei+1, ek+1]) / 4 * element_dx(m, ei) * element_dz(m, ek)
    end
    return MPI.Allreduce(weight, +, MPI.COMM_WORLD) / m.Lx
end
"The same in 3D: integral of -dRho / (Lx*Ly)."
function winkler_reference_pressure3(m, D, xs, ys, zs)
    weight = 0.0
    for ek in zs, ej in ys, ei in xs
        weight -= sum(D[n...] for n in element_nodes3(ei, ej, ek)) / 8 * element_dx(m, ei) * element_dy(m, ej) * element_dz(m, ek)
    end
    return MPI.Allreduce(weight, +, MPI.COMM_WORLD) / (m.Lx * m.Ly)
end
"Prints p0 once."
report_winkler_p0(p0, area) = MPI.Comm_rank(MPI.COMM_WORLD) == 0 && println("Winkler foundation: p0 = ", p0, " Pa (total weight / ", area, ")")
# <<< WINKLER

"Fills K and gives it to the GPU without storing it there (-matrix_free, matrix_free.jl)."
function matrix_free_assemble2!(s, C, visc, D0, dt)
    m = s.m
    spring(ex) = m.winkler_theta * m.winkler_delta_rho * m.gravity_acceleration * dt * element_dx(m, ex) / 2    # WINKLER
    matrix_free_assemble!(s.matrix_free, s.velocity_stiffness_matrix, s.da_Veloc, s.element,
        (ei, ex, ek, _) -> (visc[ei, ek],
            m.free_surface_stabilization ?
                fssa_term(m, (D0[ei, ek], D0[ei+1, ek], D0[ei, ek+1], D0[ei+1, ek+1]), dt, element_arc_dx(m, ex, ek)) : 0.0,
            m.winkler_foundation && ek == 0 ? spring(ex) : 0.0),
        (ex, ek, _) -> element_shape(m, ex, ek), (c, i, k, _) -> C[c, i, k])
end

function assemble_velocity!(s, velocity, pressure, viscosity_factor, density_variation, dt; fssa_density_variation = density_variation)  # build_veloc
    m, A, stored = s.m, s.velocity_stiffness_matrix, s.matrix_free === nothing
    stored && LibPETSc.MatZeroEntries(P, A)
    global_to_local(s.da_Veloc, velocity, s.local_velocity)
    global_to_local(s.da_Veloc, pressure, s.local_pressure)
    global_to_local(s.da_Thermal, viscosity_factor, s.local_viscosity_factor)
    global_to_local(s.da_Thermal, density_variation, s.local_density_variation)
    global_to_local(s.da_Thermal, fssa_density_variation, s.local_fssa_density_variation)
    LibPETSc.VecZeroEntries(P, s.local_pressure_rhs); LibPETSc.VecZeroEntries(P, s.local_uzawa_preconditioner)
    row = local_row(s.da_Veloc)
    PETSc.with_local_array!(s.local_pressure_rhs, s.local_uzawa_preconditioner, s.local_velocity, s.local_pressure,
        s.local_velocity_bc_mask, s.local_viscosity_factor, s.local_density_variation, s.local_fssa_density_variation;
        write = (true, true, false, false, false, false, false, false)) do f, pc, v, p, c, q, d, d0
        l2(a) = local_view(s.da_Veloc, a, 2); l1(a) = local_view(s.da_Thermal, a)
        F, PC, V, Pr, C, visc, D, D0 = l2(f), l2(pc), l2(v), l2(p), l2(c), l1(q), l1(d), l1(d0)
        si, sk, _, mi, mk, _ = Int.(LibPETSc.DMDAGetCorners(P, s.da_Veloc))
        r, r2, one_value = PInt[0], PInt[0], [0.0]
        put(a, b, x) = (r[1] = a; r2[1] = b; one_value[1] = x;
            LibPETSc.MatSetValuesLocal(P, A, PInt(1), r, PInt(1), r2, one_value, LibPETSc.ADD_VALUES))
        stored || matrix_free_assemble2!(s, C, visc, D0, dt)
        for k in sk:sk+mk-1, i in si:si+mi-1, n in 0:1
            stored || break                                        # K is already done
            if m.periodic_boundary && i == m.Nx - 1
                put(row(i, k, n), row(i, k, n), 1.0); put(row(i, k, n), row(m.Nx, k, n), -1.0)
            else
                put(row(i, k, n), row(i, k, n), 1.0 - C[n+1, i, k])
            end
        end
        Ke, values, rows, free, fe, de = zeros(8, 8), zeros(64), zeros(PInt, 8), zeros(Bool, 8), zeros(8), zeros(4)
        xs, zs = element_ranges(m, s.da_Veloc)
        # >>> WINKLER: p0 once, from the dRho of the first assembly (it includes the thermal expansion)
        if m.winkler_foundation && isnan(s.winkler_reference_pressure)
            s.winkler_reference_pressure = winkler_reference_pressure(m, D, xs, zs)
            report_winkler_p0(s.winkler_reference_pressure, "Lx")
        end
        h, p0, rho_g = s.winkler_displacement, s.winkler_reference_pressure, m.winkler_delta_rho * m.gravity_acceleration
        # <<< WINKLER
        for ek in zs, ei in xs
            dx = element_arc_dx(m, ei, ek); el = element_at(s.element, element_shape(m, ei, ek)...)
            Ke .= visc[ei, ek] .* el.Ke_veloc
            de[1] = D[ei, ek]; de[2] = D[ei+1, ek]; de[3] = D[ei, ek+1]; de[4] = D[ei+1, ek+1]
            if m.free_surface_stabilization
                x = fssa_term(m, (D0[ei, ek], D0[ei+1, ek], D0[ei, ek+1], D0[ei+1, ek+1]), dt, dx)
                for n in (2, 4, 6, 8); Ke[n, n] += x; end
            end
            # >>> WINKLER: implicit part of the spring on the w of the two basal nodes (1 and 2 of the element)
            if m.winkler_foundation && ek == 0
                k_spring = m.winkler_theta * rho_g * dt * element_dx(m, ei) / 2
                Ke[2, 2] += k_spring; Ke[4, 4] += k_spring
            end
            # <<< WINKLER
            nodes = element_nodes(m, ei, ek)
            for n in 1:4
                i, k = nodes[n]
                rows[2n-1] = row(i, k, 0); rows[2n] = row(i, k, 1)
                free[2n-1] = C[1, i, k] != 0; free[2n] = C[2, i, k] != 0
            end
            if stored
                for a in 1:8, b in 1:8; values[8(a-1)+b] = free[a] ? Ke[a, b] : 0.0; end
                LibPETSc.MatSetValuesLocal(P, A, PInt(8), rows, PInt(8), rows, values, LibPETSc.ADD_VALUES)
            end
            for a in 1:8
                PC[1, ei, ek] += el.VCe[a]^2 / Ke[a, a]
                fe[a] = -el.VCe[a] * Pr[1, ei, ek]
                for j in 1:4; fe[a] += el.VfMe[a, j] * de[j]; end
            end
            # >>> WINKLER: p0 minus the spring force of the displacement already accumulated
            if m.winkler_foundation && ek == 0
                half = element_dx(m, ei) / 2
                fe[2] += half * (p0 - rho_g * h[winkler_index(m, nodes[1][1])])
                fe[4] += half * (p0 - rho_g * h[winkler_index(m, nodes[2][1])])      # node 0 with periodic_boundary
            end
            # <<< WINKLER
            for n in 1:4, c in 1:2
                free[2n-2+c] && (F[c, nodes[n]...] += fe[2n-2+c])
            end
        end
        for k in sk:sk+mk-1, i in si:si+mi-1, n in 1:2
            if m.periodic_boundary && i == m.Nx - 1
                F[n, i, k] = 0.0
            elseif C[n, i, k] == 0
                # the pinned node keeps its boundary value, 0, as after the solve (velocity_bc_values): V there is
                # -omega*r after remove_net_rotation!, and with it the solution had a kink at the node
                F[n, i, k] = n == 1 && pinned_node(m, i, k) ? 0.0 : V[n, i, k]
            end
        end
    end
    stored && finish_matrix(A)
    for (l, g) in ((s.local_pressure_rhs, s.velocity_rhs_pressure), (s.local_uzawa_preconditioner, s.uzawa_preconditioner))
        LibPETSc.VecZeroEntries(P, g)
        LibPETSc.DMLocalToGlobal(P, s.da_Veloc, l, LibPETSc.ADD_VALUES, g)
    end
    LibPETSc.VecReciprocal(P, s.uzawa_preconditioner)
end

function solve_velocity!(s, b, x)
    LibPETSc.KSPSolve(P, s.velocity_ksp, b, x)
    Int(LibPETSc.KSPGetConvergedReason(P, s.velocity_ksp)) > 0 || error("the velocity KSP did not converge")
end

"Solves Stokes: velocity_next and pressure are updated in place (veloc_total, linear case)."
function stokes_solve!(s::StokesSolver, velocity_next, pressure, velocity, viscosity_factor, density_variation, dt;
    max_iterations = 400, fssa_density_variation = density_variation)
    assemble_velocity!(s, velocity, pressure, viscosity_factor, density_variation, dt; fssa_density_variation)
    # 16 = 4^2: G is 4 times larger in Mandyoc, so the tolerance has the same meaning
    uzawa!(s, velocity_next, pressure, 16.0, max_iterations)
    rotation_pinned(s.m) && s.m.remove_net_rotation && remove_net_rotation!(s.m, s.da_Veloc, velocity_next)
    return velocity_next
end

"""
Full annulus with free slip at the top and at the bottom: a rigid rotation (u = omega*r, w = 0) does not change the
equations. The tangential velocity of one node (i = 1, k = 0; as in the C++ code, where the column i = 0 receives
the forces of its periodic copy) is fixed to remove it from the system, and after the
solve the net rotation of the whole ring (angular momentum / moment of inertia, uniform density) is subtracted, as
StagYY does at each time step (Tackley, 2008).
"""
rotation_pinned(m::ModelParameters) = full_annulus(m) && !m.velocity_bc_top_tangential && !m.velocity_bc_bottom_tangential
pinned_node(m::ModelParameters, i, k) = rotation_pinned(m) && i == 1 && k == 0   # its tangential velocity is 0
function net_rotation(m::ModelParameters, da, velocity)
    si, sk, _, mi, mk, _ = Int.(LibPETSc.DMDAGetCorners(P, da))
    a = [0.0, 0.0]                                                  # integral of r*u dA and of r^2 dA
    PETSc.with_local_array!(velocity; write = false) do v
        V = reshape(v, 2, mi, mk)
        for k in sk:sk+mk-1, i in si:si+mi-1
            i == m.Nx - 1 && continue                               # the same nodes as i = 0
            z = node_z(m, k); r = node_radius(m, z)
            dz = (element_dz(m, max(k - 1, 0)) * (k > 0) + element_dz(m, min(k, m.Nz - 2)) * (k < m.Nz - 1)) / 2
            dx = (element_dx(m, max(i - 1, 0)) + element_dx(m, min(i, m.Nx - 2))) / 2
            dA = r * dz * dx / m.outer_radius                       # r dr dtheta
            a[1] += r * V[1, i-si+1, k-sk+1] * dA; a[2] += r^2 * dA
        end
    end
    a = MPI.Allreduce(a, +, MPI.COMM_WORLD)
    return a[1] / a[2]                                              # omega (rad/s)
end
function remove_net_rotation!(m::ModelParameters, da, velocity)
    omega = net_rotation(m, da, velocity)
    si, sk, _, mi, mk, _ = Int.(LibPETSc.DMDAGetCorners(P, da))
    PETSc.with_local_array!(velocity) do v
        V = reshape(v, 2, mi, mk)
        for k in sk:sk+mk-1, i in si:si+mi-1
            V[1, i-si+1, k-sk+1] -= omega * node_radius(m, node_z(m, k))
        end
    end
    return omega
end

# An external preconditioner of the velocity KSP (2D and 3D), e.g. the Metal multigrid of metal_experimento: called
# with the Stokes solver after the assembly, before KSPSetUp, in every Uzawa solve. It may change the KSP and PC.
const VELOCITY_PC_HOOK = Ref{Any}(nothing)

# -uzawa_monitor (set in run_scenario): prints the residual of each Uzawa iteration and the iterations of each call
const UZAWA_MONITOR = Ref(false)

"""
With vectors on the GPU, PETSc.jl gives the device memory to `with_local_array!` and needs CUDA.jl. The assembly
here runs on the CPU, so this makes `with_local_array!` use VecGetArray* (PETSc copies to and from the GPU when
needed). Call it at the top level before run_scenario (bin/mandyocjll does), so that the new methods are seen.
"""
function use_host_arrays!()
    @eval PETSc function acquire_local_array(vec::AbstractPetscVec{PLib}; read::Bool, write::Bool) where {PLib}
        pv = as_petsc_vec(vec)
        arr = write && read ? LibPETSc.VecGetArray(PLib, pv) : write ? LibPETSc.VecGetArrayWrite(PLib, pv) :
            LibPETSc.VecGetArrayRead(PLib, pv)
        return arr, arr, nothing
    end
    @eval PETSc function release_local_array(arr, ::Nothing, vec::AbstractPetscVec{PLib}; read::Bool, write::Bool) where {PLib}
        pv = as_petsc_vec(vec)
        write && read ? LibPETSc.VecRestoreArray(PLib, pv, arr) : write ? LibPETSc.VecRestoreArrayWrite(PLib, pv, arr) :
            LibPETSc.VecRestoreArrayRead(PLib, pv, arr)
        return nothing
    end
end

# PETSc log stages of the parts of a time step, for -log_view (registered on first use, the same order on all ranks)
const LOG_STAGES = Dict{String, Any}()
function log_stage(f, name)
    st = get!(() -> LibPETSc.PetscLogStageRegister(P, name), LOG_STAGES, name)
    LibPETSc.PetscLogStagePush(P, st)
    try
        return f()
    finally
        LibPETSc.PetscLogStagePop(P)
    end
end

const VOLUME_IMBALANCE_TOLERANCE = 1e-6          # net flux / inflow
const REPORTED_IMBALANCE = Ref(0.0)              # of the last warning: it is printed again only if the value changes

"""
Net volume flux of the prescribed velocity out of the boundary, divided by the inflow, and the smallest Uzawa residual that
it allows; (0, 0) if the box is open. With the normal velocity fixed on the whole boundary, G*1 is zero at the free nodes,
so no Uzawa iteration changes the sum of G^T*V, which is the net flux: the residual can not go below scale*flux^2/elements.
"""
function volume_imbalance(s, scale)
    L, flux, free = LibPETSc, s.gs_vec, s.zk_vec                           # work vectors, overwritten later in uzawa!
    L.VecSet(P, s.sk_vec, 1.0)
    L.MatMult(P, s.pressure_gradient_matrix, s.sk_vec, flux)
    L.VecPointwiseMult(P, free, flux, s.velocity_bc_mask)
    L.VecNorm(P, free, L.NORM_INFINITY) > 1e-8 * L.VecNorm(P, flux, L.NORM_INFINITY) && return 0.0, 0.0
    L.VecPointwiseMult(P, flux, flux, s.velocity_bc_values)
    net, total = L.VecSum(P, flux), L.VecNorm(P, flux, L.NORM_1)          # total = inflow + outflow
    total == 0 && return 0.0, 0.0
    elements = (s.m.Nx - 1) * (s.m.Nz - 1) * (s.m.dimensions == 3 ? s.m.Ny - 1 : 1)
    return -2net / total, scale * net^2 / elements
end
"Warns if the prescribed velocity does not conserve volume in a closed box; returns the smallest residual that it allows."
function check_volume_balance(s, scale)
    imbalance, floor_residual = volume_imbalance(s, scale)
    abs(imbalance) > VOLUME_IMBALANCE_TOLERANCE || return floor_residual
    isapprox(imbalance, REPORTED_IMBALANCE[]; rtol = 1e-3) && return floor_residual
    REPORTED_IMBALANCE[] = imbalance
    MPI.Comm_rank(MPI.COMM_WORLD) == 0 || return floor_residual
    reached = floor_residual < s.m.uzawa_residual_tolerance
    @warn "the boundary velocity does not conserve volume in a closed box: " * (reached ? "denok can still be reached" :
        "the Uzawa iterations can not reach denok; correct the boundary velocity") net_flux_over_inflow = imbalance smallest_residual =
        floor_residual denok = s.m.uzawa_residual_tolerance
    return floor_residual
end

const UZAWA_DIVERGENCE = 1e6                     # stops when the residual is this many times its minimum

"""
With the direct solver each solve with K is one forward and backward substitution (KSP preonly). GMRES, the type of
PETSc when none is given (as in the C++ code), needs three for the same solution: the norm of the right side, the
initial residual and its only iteration. `-veloc_ksp_type gmres` restores it.
"""
single_solve(s) = LibPETSc.KSPGetType(P, s.velocity_ksp) == "preonly"

"""
One step of iterative refinement of K x = b, once per Stokes problem. The correction measures the error of the
factorization; if it is larger than rtol, the solves go back to GMRES for the rest of the run.
"""
function check_factorization!(s, b, x)
    L, r, d = LibPETSc, s.gs_vec, s.uk_vec                                 # work vectors, not in use before the iterations
    L.MatMult(P, s.velocity_stiffness_matrix, x, r)
    L.VecAYPX(P, r, -1.0, b)                                               # r = b - K x
    solve_velocity!(s, r, d)
    L.VecAXPY(P, x, 1.0, d)
    correction, solution = Float64(L.VecNorm(P, d, L.NORM_2)), Float64(L.VecNorm(P, x, L.NORM_2))
    UZAWA_MONITOR[] && MPI.Comm_rank(MPI.COMM_WORLD) == 0 && println("  direct solver: relative correction ", correction / solution)
    correction <= max(s.m.solver_relative_tolerance, 1e-10) * solution && return nothing
    MPI.Comm_rank(MPI.COMM_WORLD) == 0 && @warn "the direct solver is not accurate enough alone: using GMRES with it" correction / solution
    L.KSPSetType(P, s.velocity_ksp, "gmres")
    L.KSPSetInitialGuessNonzero(P, s.velocity_ksp, L.PETSC_TRUE)
    solve_velocity!(s, b, x)
    return nothing
end

"""
Uzawa conjugate gradients on the pressure (solve_veloc), after the assembly; `scale` converts the residual to Mandyoc. If the
residual grows without bound, it stops and returns the velocity and the pressure of the smallest residual.
"""
function uzawa!(s, velocity_next, pressure, scale, max_iterations)
    L, K, G = LibPETSc, s.velocity_stiffness_matrix, s.pressure_gradient_matrix
    M, mask = s.uzawa_preconditioner, s.velocity_bc_mask
    floor_residual = check_volume_balance(s, scale)
    L.KSPSetOperators(P, s.velocity_ksp, K, K)
    L.KSPSetFromOptions(P, s.velocity_ksp)
    L.KSPSetTolerances(P, s.velocity_ksp, s.m.solver_relative_tolerance, 1e-50, 1e5, PInt(10000))
    VELOCITY_PC_HOOK[] === nothing || log_stage(() -> VELOCITY_PC_HOOK[](s), "SetupPC")   # external preconditioner
    single = single_solve(s)                                               # after the hook, which may change the KSP
    L.KSPSetInitialGuessNonzero(P, s.velocity_ksp, single ? L.PETSC_FALSE : L.PETSC_TRUE)
    log_stage(() -> L.KSPSetUp(P, s.velocity_ksp), "SetupPC")             # GAMG setup in its own stage
    solve_velocity!(s, s.velocity_rhs_pressure, velocity_next)             # K V0 = F
    single && check_factorization!(s, s.velocity_rhs_pressure, velocity_next)
    L.VecPointwiseMult(P, velocity_next, velocity_next, mask)
    L.VecAXPY(P, velocity_next, 1.0, s.velocity_bc_values)
    L.MatMultTranspose(P, G, velocity_next, s.rk_vec2)                     # r0 = G^T V0
    L.VecPointwiseMult(P, s.zk_vec2, M, s.rk_vec2)
    residual() = scale * Float64(L.VecDot(P, s.rk_vec2, s.rk_vec2))        # denok
    s.uzawa_residual = residual(); s.uzawa_iterations = 0
    monitor = UZAWA_MONITOR[] && MPI.Comm_rank(MPI.COMM_WORLD) == 0
    start = MPI.Wtime()
    monitor && println("  uzawa 0: residual ", s.uzawa_residual, " (tolerance ", s.m.uzawa_residual_tolerance, ")")
    best, best_velocity, best_pressure = s.uzawa_residual, L.VecDuplicate(P, velocity_next), L.VecDuplicate(P, pressure)
    keep_best() = (L.VecCopy(P, velocity_next, best_velocity); L.VecCopy(P, pressure, best_pressure))
    keep_best()
    for k in 1:max_iterations-1
        s.uzawa_residual > max(s.m.uzawa_residual_tolerance, 2floor_residual) || break    # what is left can not be reduced
        if k == 1
            L.VecCopy(P, s.zk_vec2, s.sk_vec)
        else
            L.VecCopy(P, s.zk_vec2, s.zk_vec)
            L.VecPointwiseMult(P, s.zk_vec2, M, s.rk_vec2)
            beta = L.VecDot(P, s.zk_vec2, s.rk_vec2) / L.VecDot(P, s.zk_vec, s.rk_vec)   # betak
            L.VecAYPX(P, s.sk_vec, beta, s.zk_vec2)
        end
        L.MatMult(P, G, s.sk_vec, s.gs_vec)
        L.VecPointwiseMult(P, s.gs_vec, s.gs_vec, mask)
        solve_velocity!(s, s.gs_vec, s.uk_vec)                             # K uk = G sk
        L.VecPointwiseMult(P, s.uk_vec, s.uk_vec, mask)
        alpha = L.VecDot(P, s.zk_vec2, s.rk_vec2) / L.VecDot(P, s.gs_vec, s.uk_vec)      # alphak
        L.VecAXPY(P, pressure, alpha, s.sk_vec)
        L.VecAXPY(P, velocity_next, -alpha, s.uk_vec)
        L.VecCopy(P, s.rk_vec2, s.rk_vec)
        L.MatMultTranspose(P, G, s.uk_vec, s.rk_vec2)
        L.VecAYPX(P, s.rk_vec2, -alpha, s.rk_vec)
        s.uzawa_iterations = k; s.uzawa_residual = residual()
        monitor && println("  uzawa ", k, ": residual ", s.uzawa_residual)
        s.uzawa_residual < best && (best = s.uzawa_residual; keep_best())
        s.uzawa_residual > UZAWA_DIVERGENCE * best && break
    end
    if s.uzawa_residual > UZAWA_DIVERGENCE * best || isnan(s.uzawa_residual)
        L.VecCopy(P, best_velocity, velocity_next); L.VecCopy(P, best_pressure, pressure)
        s.uzawa_residual = best
    end
    L.VecDestroy(P, best_velocity); L.VecDestroy(P, best_pressure)
    monitor && (println("  uzawa: ", s.uzawa_iterations, " iterations, ", round(MPI.Wtime() - start; digits = 1), " s"); flush(stdout))
    s.uzawa_residual > s.m.uzawa_residual_tolerance && MPI.Comm_rank(MPI.COMM_WORLD) == 0 &&
        @warn "Uzawa stopped before reaching the tolerance" s.uzawa_residual
    return velocity_next
end

"density_variation (dRho) = a*T - g*rho, with a = alpha*g*rho_mantle (calc_drho)."
function calc_density_variation!(m, density_variation, temperature, density_field)
    a = m.thermal_expansion_coefficient * m.gravity_acceleration * m.mantle_density
    PETSc.with_local_array!(density_variation, temperature, density_field; write = (true, false, false)) do d, T, rho
        d .= a .* T .- m.gravity_acceleration .* rho
    end
end

"Particles -> mesh (Swarm2Mesh_2d): nodal density and mean viscosity of each element."
function swarm_to_mesh!(m, particle_swarm, da_Thermal, density_field, viscosity_factor, layer_density, layer_viscosity)
    lv() = LibPETSc.DMCreateLocalVector(P, da_Thermal); gv() = LibPETSc.DMCreateGlobalVector(P, da_Thermal)
    l = (lv(), lv(), lv(), lv()); g = (gv(), gv())                  # rho, weight, viscosity, count
    PETSc.with_local_array!(l...) do ra, ca, va, na
        R, W, V, N = local_view(da_Thermal, ra), local_view(da_Thermal, ca), local_view(da_Thermal, va), local_view(da_Thermal, na)
        fill!(R, 0); fill!(W, 0); fill!(V, 0); fill!(N, 0)
        with_field(particle_swarm, PIC_COORDINATES, Float64) do coor
        with_field(particle_swarm, "layer", PInt) do layer
            for p in eachindex(layer)
                (i, rx), (k, rz) = locate_x(m, coor[2p-1]), locate_z(m, coor[2p])
                rho = layer_density[layer[p]+1]; eta = layer_viscosity[layer[p]+1]
                for (ii, kk, w) in ((i, k, (1 - rx) * (1 - rz)), (i + 1, k, rx * (1 - rz)), (i, k + 1, (1 - rx) * rz), (i + 1, k + 1, rx * rz))
                    R[ii, kk] += w * rho; W[ii, kk] += w
                end
                V[i, k] += m.use_viscosity_harmonic_mean ? 1 / eta : eta; N[i, k] += 1
            end
        end end
    end
    for (num, den, out) in ((l[1], l[2], density_field), (l[3], l[4], viscosity_factor))
        for (a, b) in ((num, g[1]), (den, g[2]))
            LibPETSc.VecZeroEntries(P, b); LibPETSc.DMLocalToGlobal(P, da_Thermal, a, LibPETSc.ADD_VALUES, b)
        end
        harmonic = out === viscosity_factor && m.use_viscosity_harmonic_mean
        PETSc.with_local_array!(out, g[1], g[2]) do o, a, b
            for n in eachindex(o)                                   # no particles: keep the previous value
                b[n] > 0 && (o[n] = harmonic ? b[n] / a[n] : a[n] / b[n])
            end
        end
    end
    foreach(v -> LibPETSc.VecDestroy(P, v), (l..., g...))
end
