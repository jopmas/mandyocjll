# 2D thermal equation (DMT.cpp, DM1_2d.cpp and thermal_Ke.cpp): bilinear elements, theta scheme
# and streamline artificial diffusion. Include after particle_swarm.jl.
# Not covered: the T_initial initial conditions.

struct ElementMatrices
    NT::Matrix{Float64}; NT_x::Matrix{Float64}; NT_z::Matrix{Float64}  # NT, NT_x, NT_z [node, point]
    gauss_weight::Vector{Float64}    # prodH*volume; here with the 1/4 Jacobian, which Mandyoc leaves out
    TKe::Matrix{Float64}; TMe::Matrix{Float64}; TFe::Vector{Float64}   # TKe, TMe, TFe
    inverse_radius::Vector{Float64}  # new: 1/r at each point in the annulus (curvature terms of Stokes); 0 in a box
end

"""
montaKeThermal_general_2d, for an element of size dx x dz. In the annulus (`z_bottom`: z of its lower nodes) the
element is bilinear in (theta, r): NT_x = (1/r) dN/dtheta, NT_z = dN/dr and the weights have the area r dtheta dr, so
the matrices below (and those of Stokes and of the advection) are those of the polar coordinates.
"""
function ElementMatrices(m::ModelParameters, dx, dz, z_bottom = 0.0)
    g = (-sqrt(0.6), 0.0, sqrt(0.6)); w = (5 / 9, 8 / 9, 5 / 9)      # r06, r5p9, r8p9
    NT, NT_x, NT_z = zeros(4, 9), zeros(4, 9), zeros(4, 9); gw = zeros(9); inv_r = zeros(9)
    q = 0
    for c in 1:3, a in 1:3
        q += 1; kx, kz = g[a], g[c]; gw[q] = w[a] * w[c] * dx * dz / 4
        z = z_bottom + (1 + kz) * dz / 2
        s = metric_x(m, z)                                          # R_outer/r: d/dx of the logical x -> (1/r) d/dtheta
        gw[q] /= s                                                  # r dtheta dr = (r/R_outer) dx dz
        inv_r[q] = inverse_radius(m, z)
        n = 0
        for ez in (-1, 1), ex in (-1, 1)
            n += 1
            NT[n, q] = (1 + ex * kx) * (1 + ez * kz) / 4
            NT_x[n, q] = ex * (1 + ez * kz) / 2 / dx * s
            NT_z[n, q] = (1 + ex * kx) * ez / 2 / dz
        end
    end
    TKe = [sum(gw[q] * (NT_x[i, q] * NT_x[j, q] + NT_z[i, q] * NT_z[j, q]) for q in 1:9) for i in 1:4, j in 1:4]
    TMe = [sum(gw[q] * NT[i, q] * NT[j, q] for q in 1:9) for i in 1:4, j in 1:4]
    TFe = [sum(gw[q] * NT[i, q] for q in 1:9) / m.heat_capacity for i in 1:4]
    return ElementMatrices(NT, NT_x, NT_z, gw, TKe, TMe, TFe, inv_r)
end
ElementMatrices(m::ModelParameters) = ElementMatrices(m, element_size_x(m), element_size_z(m))   # uniform mesh

"""
Element matrices of each size of element, built when first used: a single one in a uniform mesh, a few in a
refined mesh (the sizes of the refined zones and of the transitions).
"""
struct ElementSizes{E, N}
    make::Function                       # (sizes...) -> matrices
    table::Dict{NTuple{N, Float64}, E}
end
ElementSizes{E, N}(make) where {E, N} = ElementSizes{E, N}(make, Dict{NTuple{N, Float64}, E}())
element_at(es::ElementSizes, sizes...) = get!(() -> es.make(sizes...), es.table, sizes)

# montaKeThermal_simplif_2d: advection + artificial diffusion + diffusion
function advection_diffusion!(TCe, e::ElementMatrices, m, u, w, kappa, dx, dz)
    eps_upwind(a) = a < -1 ? -1 - 1 / a : a <= 1 ? 0.0 : 1 - 1 / a   # eps
    kappa_arti = (eps_upwind(u * dx / 2kappa) * u * dx + eps_upwind(w * dz / 2kappa) * w * dz) / 2
    speed2 = u^2 + w^2                                              # mod_vv^2
    fill!(TCe, 0.0)
    @inbounds for q in 1:9, j in 1:4
        advection = e.gauss_weight[q] * (e.NT_x[j, q] * u + e.NT_z[j, q] * w)   # NT_V
        for i in 1:4
            upwind = speed2 > 0 ? kappa_arti * (e.NT_x[i, q] * u + e.NT_z[i, q] * w) / speed2 : 0.0  # NT_u
            TCe[i, j] += (e.NT[i, q] + upwind) * advection
        end
    end
    TCe .+= kappa .* e.TKe
    return TCe
end

mutable struct ThermalSolver{D, V, M, K}
    m::ModelParameters
    element::ElementSizes{ElementMatrices, 3}   # matrices of each element size (element_shape)
    da_Thermal::D                        # da_Thermal
    da_Veloc::D                          # da_Veloc
    thermal_matrix_lhs::M                # TA
    thermal_rhs::V                       # Tf
    thermal_ksp::K                       # T_ksp
    temperature_bc_values::V             # Temper_0
    temperature_bc_mask::V               # Temper_Cond (1 = free, 0 = fixed)
    local_temperature::V                 # local_Temper
    local_temperature_bc_mask::V         # local_TC
    local_thermal_rhs::V                 # local_FT
    local_radiogenic_heat_field::V       # local_geoq_H
    local_thermal_diffusivity_field::V   # local_geoq_kappa
    local_melt_increment_field::V        # local_dPhi
    local_latent_depth_field::V          # local_geoq_latent_z (latent heat of the reactions)
    local_latent_temperature_field::V    # local_geoq_latent_T
    local_velocity::V                    # local_V
    iterations::Int
end

const P = petsclib   # shorthand
function local_view(da, a, dof = 1)      # array with global indices, ghosts included
    gx, gz, _, gm, gn, _ = LibPETSc.DMDAGetGhostCorners(P, da)
    gx, gz, gm, gn = Int(gx), Int(gz), Int(gm), Int(gn)
    return dof == 1 ? OffsetArray(reshape(a, gm, gn), gx:gx+gm-1, gz:gz+gn-1) :
        OffsetArray(reshape(a, dof, gm, gn), 1:dof, gx:gx+gm-1, gz:gz+gn-1)
end
"Fills a global Vec of the mesh with f(i, k)."
function fill_field!(vec, da, f, dof = 1)
    si, sk, _, mi, mk, _ = LibPETSc.DMDAGetCorners(P, da)
    PETSc.with_local_array!(vec) do a
        n = 0
        for k in sk:sk+mk-1, i in si:si+mi-1
            v = f(Int(i), Int(k))
            for c in 1:dof
                a[n+=1] = dof == 1 ? v : v[c]
            end
        end
    end
    return vec
end
global_to_local(da, g, l) = LibPETSc.DMGlobalToLocal(P, da, g, LibPETSc.INSERT_VALUES, l)

function ThermalSolver(m::ModelParameters, da_Thermal, da_Veloc, temperature)   # create_thermal
    global_vec() = LibPETSc.DMCreateGlobalVector(P, da_Thermal)
    local_vec() = LibPETSc.DMCreateLocalVector(P, da_Thermal)
    LibPETSc.DMSetMatType(P, da_Thermal, "aij")
    mask = fill_field!(global_vec(), da_Thermal, function (i, k)
        fixed = (k == 0 && m.temperature_bc_bottom) || (k == m.Nz - 1 && m.temperature_bc_top)
        m.periodic_boundary || (fixed |= (i == 0 && m.temperature_bc_left) || (i == m.Nx - 1 && m.temperature_bc_right))
        fixed ? 0.0 : 1.0
    end)
    bc_values = global_vec()
    PETSc.with_local_array!(bc_values, temperature, mask; write = (true, false, false)) do b, T, c
        b .= T .* (1 .- c)
    end
    ksp = LibPETSc.KSPCreate(P, MPI.COMM_WORLD)
    LibPETSc.KSPSetOptionsPrefix(P, ksp, "thermal_")
    s = ThermalSolver(m, ElementSizes{ElementMatrices, 3}((dx, dz, zb) -> ElementMatrices(m, dx, dz, zb)), da_Thermal, da_Veloc, LibPETSc.DMCreateMatrix(P, da_Thermal),
        global_vec(), ksp, bc_values, mask, local_vec(), local_vec(), local_vec(), local_vec(), local_vec(), local_vec(),
        local_vec(), local_vec(), LibPETSc.DMCreateLocalVector(P, da_Veloc), 0)
    global_to_local(da_Thermal, mask, s.local_temperature_bc_mask)
    return s
end

# An element belongs to the rank that owns its lower left node (DMDAGetElementCorners_2d).
function element_ranges(m, da)
    si, sk, _, mi, mk, _ = Int.(LibPETSc.DMDAGetCorners(P, da))
    return si:min(si + mi, m.Nx - 1)-1, sk:min(sk + mk, m.Nz - 1)-1
end

function effective_diffusivity(m, kappa, T, i, k)                   # kappa_eff
    m.high_diffusivity_in_asthenosphere || return kappa
    mean = (T[i, k] + T[i+1, k] + T[i, k+1] + T[i+1, k+1]) / 4      # tt_mean
    mean > 1330.0 && (kappa = m.thermal_diffusivity * (1 + (mean - 1330.0) * 5))
    return min(kappa, 50m.thermal_diffusivity)
end

"""
Latent heat of the reactions: heat capacity (with the entropy that changes with the temperature) divided by cp, in an
element. The element matrices are multiplied by it, with the diffusivity divided by it: the diffusion does not change.
"""
function latent_capacity(m, T, LT, i, k)
    m.use_latent_heat || return 1.0
    kelvin = (T[i, k] + T[i+1, k] + T[i, k+1] + T[i+1, k+1]) / 4 + 273.0
    # positive, even with a table that is not consistent
    return max(1 + kelvin * (LT[i, k] + LT[i+1, k] + LT[i, k+1] + LT[i+1, k+1]) / 4 / m.heat_capacity, 0.1)
end

function mean_velocity(V, i, k)                                     # vv
    u = (V[1, i, k] + V[1, i+1, k] + V[1, i, k+1] + V[1, i+1, k+1]) / 4
    w = (V[2, i, k] + V[2, i+1, k] + V[2, i, k+1] + V[2, i+1, k+1]) / 4
    return u, w
end

function assemble_lhs!(s::ThermalSolver, velocity_next, dt)         # AssembleA_Thermal_2d
    m, A = s.m, s.thermal_matrix_lhs
    LibPETSc.MatZeroEntries(P, A)
    global_to_local(s.da_Veloc, velocity_next, s.local_velocity)
    gx, gz, _, gm, _, _ = Int.(LibPETSc.DMDAGetGhostCorners(P, s.da_Thermal))
    row(i, k) = (i - gx) + (k - gz) * gm                            # local index with ghosts, 0-based
    PETSc.with_local_array!(s.local_velocity, s.local_temperature, s.local_temperature_bc_mask,
        s.local_thermal_diffusivity_field, s.local_latent_temperature_field; write = false) do v, t, c, kf, lt
        V = local_view(s.da_Veloc, v, 2)
        T, C, kappa, LT = local_view(s.da_Thermal, t), local_view(s.da_Thermal, c), local_view(s.da_Thermal, kf), local_view(s.da_Thermal, lt)
        si, sk, _, mi, mk, _ = Int.(LibPETSc.DMDAGetCorners(P, s.da_Thermal))
        r1, r2 = PInt[0], PInt[0]; one_value = [0.0]
        put(r, c, x) = (r1[1] = r; r2[1] = c; one_value[1] = x;
            LibPETSc.MatSetValuesLocal(P, A, PInt(1), r1, PInt(1), r2, one_value, LibPETSc.ADD_VALUES))
        for k in sk:sk+mk-1, i in si:si+mi-1
            if m.periodic_boundary && i == m.Nx - 1                 # T[Nx-1] = T[0]
                put(row(i, k), row(i, k), 1.0); put(row(i, k), row(m.Nx, k), -1.0)
            else
                put(row(i, k), row(i, k), 1.0 - C[i, k])
            end
        end
        TCe = zeros(4, 4); values = zeros(16); index = zeros(PInt, 4)
        for ek in element_ranges(m, s.da_Thermal)[2], ei in element_ranges(m, s.da_Thermal)[1]
            u, w = mean_velocity(V, ei, ek)
            e = element_at(s.element, element_shape(m, ei, ek)...)
            # physical sizes for the artificial diffusion (the arc length in the annulus)
            capacity = latent_capacity(m, T, LT, ei, ek)
            advection_diffusion!(TCe, e, m, u, w, effective_diffusivity(m, kappa[ei, ek], T, ei, ek) / capacity, element_arc_dx(m, ei, ek), element_dz(m, ek))
            right = m.periodic_boundary && ei == m.Nx - 2 ? m.Nx : ei + 1
            nodes = ((ei, ek), (right, ek), (ei, ek + 1), (right, ek + 1))
            for a in 1:4
                index[a] = row(nodes[a]...)
                free = C[nodes[a]...] != 0
                for b in 1:4                                        # PETSc reads row by row
                    values[4(a-1)+b] = free ? capacity * (e.TMe[a, b] + m.thermal_time_theta * dt * TCe[a, b]) : 0.0
                end
            end
            LibPETSc.MatSetValuesLocal(P, A, PInt(4), index, PInt(4), index, values, LibPETSc.ADD_VALUES)
        end
    end
    LibPETSc.MatAssemblyBegin(P, A, LibPETSc.MAT_FINAL_ASSEMBLY)
    LibPETSc.MatAssemblyEnd(P, A, LibPETSc.MAT_FINAL_ASSEMBLY)
end

function assemble_rhs!(s::ThermalSolver, velocity, dt)              # AssembleF_Thermal_2d
    m = s.m
    one_minus_theta = 1 - m.thermal_time_theta                      # comp_alpha_thermal
    global_to_local(s.da_Veloc, velocity, s.local_velocity)
    LibPETSc.VecZeroEntries(P, s.local_thermal_rhs)
    PETSc.with_local_array!(s.local_thermal_rhs, s.local_velocity, s.local_temperature, s.local_temperature_bc_mask,
        s.local_thermal_diffusivity_field, s.local_radiogenic_heat_field, s.local_melt_increment_field,
        s.local_latent_depth_field, s.local_latent_temperature_field; write = (true, ntuple(_ -> false, 8)...)) do f, v, t, c, kf, h, dp, lz, lt
        V = local_view(s.da_Veloc, v, 2); lv(a) = local_view(s.da_Thermal, a)
        F, T, C, kappa, H, dPhi, LZ, LT = lv(f), lv(t), lv(c), lv(kf), lv(h), lv(dp), lv(lz), lv(lt)
        TCe = zeros(4, 4)
        for ek in element_ranges(m, s.da_Thermal)[2], ei in element_ranges(m, s.da_Thermal)[1]
            u, w = mean_velocity(V, ei, ek)
            e = element_at(s.element, element_shape(m, ei, ek)...)
            # physical sizes for the artificial diffusion (the arc length in the annulus)
            capacity = latent_capacity(m, T, LT, ei, ek)
            advection_diffusion!(TCe, e, m, u, w, effective_diffusivity(m, kappa[ei, ek], T, ei, ek) / capacity, element_arc_dx(m, ei, ek), element_dz(m, ek))
            old = ((ei, ek), (ei + 1, ek), (ei, ek + 1), (ei + 1, ek + 1))
            right = m.periodic_boundary && ei == m.Nx - 2 ? m.Nx : ei + 1
            new = ((ei, ek), (right, ek), (ei, ek + 1), (right, ek + 1))
            heat = 0.0                                              # H_efetivo
            m.use_radiogenic_heating && (heat += sum(H[n...] for n in old) / 4)
            if m.use_adiabatic_heating
                kelvin = sum(T[n...] for n in old) / 4 + 273.0      # T_mean
                heat -= kelvin * m.thermal_expansion_coefficient * m.gravity_acceleration * w
            end
            if m.use_latent_heat                                    # -T dS/dP DP/Dt, with DP/Dt = -rho g w
                heat += (sum(T[n...] for n in old) / 4 + 273.0) * (sum(LZ[n...] for n in old) / 4) * w
            end
            if m.use_magmatism                                      # latent heat of the melt of the last update
                kelvin = sum(T[n...] for n in old) / 4 + 273.0
                # the C++ code uses dS = 400 here, whatever magmatism_dS is (bug 23)
                heat -= kelvin * m.melting_entropy * (sum(dPhi[n...] for n in old) / 4) / dt
            end
            for a in 1:4
                C[new[a]...] == 0 && continue
                x = dt * e.TFe[a] * heat
                for b in 1:4
                    x += T[old[b]...] * capacity * (e.TMe[a, b] - one_minus_theta * dt * TCe[a, b])
                end
                F[new[a]...] += x
            end
        end
        si, sk, _, mi, mk, _ = Int.(LibPETSc.DMDAGetCorners(P, s.da_Thermal))
        for k in sk:sk+mk-1, i in si:si+mi-1
            if m.periodic_boundary && i == m.Nx - 1
                F[i, k] = 0.0
            elseif C[i, k] == 0
                F[i, k] = T[i, k]
            end
        end
    end
    LibPETSc.VecZeroEntries(P, s.thermal_rhs)
    LibPETSc.DMLocalToGlobal(P, s.da_Thermal, s.local_thermal_rhs, LibPETSc.ADD_VALUES, s.thermal_rhs)
end

"""
Heat flow at the base (Heat_flow_at_the_base): after the solve, the bottom row is the row above it plus the
temperature step of the flow through one element, with the conductivity of the mantle (kappa*RHOM*c).
"""
function basal_heat_flow!(s::ThermalSolver, temperature)
    m = s.m
    step = m.basal_heat_flow * element_dz(m, 0) / (m.thermal_diffusivity * m.mantle_density * m.heat_capacity)  # delta_T_basal
    _, sk, _, mi, mk, _ = Int.(LibPETSc.DMDAGetCorners(P, s.da_Thermal))
    sk == 0 || return temperature        # the rank does not own the bottom row
    mk >= 2 || error("basal_heat needs at least two rows of nodes per rank in z")
    PETSc.with_local_array!(temperature) do t
        T = reshape(t, mi, mk)
        T[:, 1] .= T[:, 2] .+ step
    end
    return temperature
end

"One step: temperature (Temper) is updated in place. Nodal/element fields as in Mandyoc."
function thermal_step!(s::ThermalSolver, temperature, velocity, velocity_next,
    radiogenic_heat_field, thermal_diffusivity_field, time_step_seconds; melt_increment_field = nothing, latent_heat_fields = nothing)  # build_thermal + solve_thermal
    global_to_local(s.da_Thermal, temperature, s.local_temperature)
    melt_increment_field === nothing || global_to_local(s.da_Thermal, melt_increment_field, s.local_melt_increment_field)
    if latent_heat_fields !== nothing
        global_to_local(s.da_Thermal, latent_heat_fields[1], s.local_latent_depth_field)
        global_to_local(s.da_Thermal, latent_heat_fields[2], s.local_latent_temperature_field)
    end
    global_to_local(s.da_Thermal, radiogenic_heat_field, s.local_radiogenic_heat_field)
    global_to_local(s.da_Thermal, thermal_diffusivity_field, s.local_thermal_diffusivity_field)
    assemble_lhs!(s, velocity_next, time_step_seconds)
    assemble_rhs!(s, velocity, time_step_seconds)
    A, ksp = s.thermal_matrix_lhs, s.thermal_ksp
    LibPETSc.KSPSetOperators(P, ksp, A, A)
    LibPETSc.KSPSetFromOptions(P, ksp)
    LibPETSc.KSPSetTolerances(P, ksp, s.m.solver_relative_tolerance, 1e-50, 1e5, PInt(10000))
    LibPETSc.KSPSolve(P, ksp, s.thermal_rhs, temperature)
    s.iterations = LibPETSc.KSPGetIterationNumber(P, ksp)
    PETSc.with_local_array!(temperature, s.temperature_bc_mask, s.temperature_bc_values; write = (true, false, false)) do T, c, b
        T .= T .* c .+ b
    end
    s.m.basal_heat_flow > 0 && basal_heat_flow!(s, temperature)
    Int(LibPETSc.KSPGetConvergedReason(P, ksp)) > 0 || error("the thermal KSP did not converge")
    return temperature
end
