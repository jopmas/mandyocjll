# New names: docs/rename_table.csv. The comment keeps the old name of Mandyoc
# (names without a comment are the same as in Mandyoc, or new in this project).
Base.@kwdef struct ModelParameters
    dimensions::Int = 2                        # dimensions
    Nx::Int = 101                              # Nx
    Ny::Int = 2                                # Ny (3D)
    Nz::Int = 31                               # Nz
    Px::Int = -1                               # Px (ranks in x; -1: chosen by PETSc)
    Py::Int = -1                               # Py (3D)
    Pz::Int = -1                               # Pz
    Lx::Float64 = 1000.0e3                     # Lx
    Ly::Float64 = 0.0                          # Ly (3D)
    domain_depth::Float64 = 300.0e3            # depth
    particles_per_element_x::Int = 9           # nx_ppe
    particles_per_element_y::Int = 1           # ny_ppe (3D)
    particles_per_element_z::Int = 9           # nz_ppe
    particles_perturb_factor::Float64 = 0.5    # particles_perturb_factor
    random_seed::UInt64 = 1                    # seed
    use_runge_kutta_4::Bool = true             # RK4
    periodic_boundary::Bool = false            # periodic_boundary
    boundary_offset::Float64 = 1.0e-7          # epsilon_x
    advection_stencil_width::Int = 2           # new: mesh used only for advection (see the RK4 bug)
    # new: coordinates of the nodes of a mesh refined in x, y or z (mesh_from_ascii, x_nodes.txt...); empty: uniform
    x_nodes::Vector{Float64} = Float64[]       # 0 to Lx
    y_nodes::Vector{Float64} = Float64[]       # 0 to Ly (3D)
    z_nodes::Vector{Float64} = Float64[]       # -depth to 0
    thermal_time_theta::Float64 = 0.5          # alpha_thermal
    thermal_diffusivity::Float64 = 1.0e-6      # kappa
    thermal_expansion_coefficient::Float64 = 3.28e-5  # alpha_exp_thermo
    gravity_acceleration::Float64 = 10.0       # gravity
    heat_capacity::Float64 = 1250.0            # c_heat_capacity
    basal_heat_flow::Float64 = -1.0            # basal_heat (W/m2; <= 0: not used)
    use_radiogenic_heating::Bool = false       # WITH_RADIOGENIC_H
    use_adiabatic_heating::Bool = false        # WITH_ADIABATIC_H
    use_latent_heat::Bool = false              # latent_heat (metamorphism.jl)
    high_diffusivity_in_asthenosphere::Bool = false   # high_kappa_in_asthenosphere
    temperature_bc_top::Bool = true            # bcT_top   (true = fixed)
    temperature_bc_bottom::Bool = true         # bcT_bot
    temperature_bc_left::Bool = false          # bcT_left
    temperature_bc_right::Bool = false         # bcT_right
    temperature_bc_front::Bool = true          # bcT_front (3D, y = 0)
    temperature_bc_back::Bool = true           # bcT_back (3D, y = Ly)
    solver_relative_tolerance::Float64 = 1.0e-5                     # rtol
    mantle_density::Float64 = 3300.0           # RHOM
    uzawa_residual_tolerance::Float64 = 1.0e-4 # denok_min
    nonlinear_residual_tolerance::Float64 = 1.0e-14  # Xi_min
    use_nonlinear_method::Bool = false         # WITH_NON_LINEAR
    use_plasticity::Bool = true                # PLASTICITY
    rheology_model::Int = 0                    # rheol
    reference_viscosity::Float64 = 1.0e21      # visco_r
    max_viscosity::Float64 = 1.0e25            # visc_MAX
    min_viscosity::Float64 = 1.0e17            # visc_MIN
    use_viscosity_factor::Bool = true          # geoq_on
    viscosity_factor_scale::Float64 = 1.0      # escala_viscosidade
    use_pressure_in_rheology::Bool = true      # pressure_in_rheol
    constant_rheology_pressure::Float64 = -1.0 # pressure_const (< 0: not used)
    air_layer_thickness::Float64 = 0.0         # h_air
    weakening_min::Float64 = 0.05              # weakening_min
    weakening_max::Float64 = 1.05              # weakening_max
    sticky_blanket_air::Bool = false           # sticky_blanket_air
    air_threshold_density::Float64 = 100.0     # air_threshold_density
    use_strain_healing::Bool = false           # strain_healing
    strain_healing_rate::Float64 = 3.17e-14    # A_healing (1/s)
    strain_healing_activation_factor::Float64 = 10.0   # k_healing
    strain_healing_reference_temperature::Float64 = 0.0 # T0_healing
    use_shear_heating::Bool = false            # WITH_SHEAR_H
    shear_heating_scale_factor::Float64 = 1.0  # Xi_shear
    temperature_difference::Float64 = 1500.0   # Delta_T
    use_magmatism::Bool = false                # magmatism_flag
    use_melt_extraction::Bool = true           # magmatism_extraction_flag
    magmatic_layer::Int = 0                    # magmatic_layer (layer of the extruded magma)
    solidus_reference_temperature::Float64 = 1080.0           # Ts0 (deg C)
    solidus_pressure_gradient::Float64 = 3.4e-3 / (3300.0 * 10)  # dTsdP (K/Pa)
    solidus_depletion_gradient::Float64 = 440.0               # dTsdX (K)
    melting_entropy::Float64 = 400.0           # dS (J/kg/K)
    # new: oceanic crust and residual mantle made at the ridges (oceanic_crust.jl), with the solidus above
    use_oceanic_crust::Bool = false            # oceanic_crust
    oceanic_crust_layer::Int = -1              # oceanic_crust_layer
    oceanic_crust_sources::Vector{Int} = Int[] # oceanic_crust_sources (mantle layers that melt)
    oceanic_crust_max_thickness::Float64 = 30.0e3   # oceanic_crust_max_thickness (m)
    oceanic_crust_ridge_depth::Float64 = 30.0e3     # oceanic_crust_ridge_depth (m)
    oceanic_mantle_layer::Int = -1             # oceanic_mantle_layer (-1: the residual mantle keeps its layer)
    oceanic_mantle_min_melt::Float64 = 0.05    # oceanic_mantle_min_melt (melt fraction)
    # new: the mantle that crosses the 660 km changes layer (mantle_transition.jl)
    use_mantle_transition::Bool = false        # mantle_transition
    mantle_transition_depth::Float64 = 660.0e3 # mantle_transition_depth (m below the top of the model)
    mantle_transition_upper::Vector{Int} = Int[] # mantle_transition_upper (layers of the upper mantle; the first one receives the mantle that rises)
    mantle_transition_lower::Int = 0           # mantle_transition_lower (layer of the lower mantle)
    initial_dynamic_range::Bool = false        # initial_dynamic_range
    max_time_step::Float64 = 1.0e6             # dt_MAX (years)
    time_step_subdivision::Float64 = 1.0       # sub_division_time_step
    use_direct_solver::Bool = true             # direct_solver
    free_surface_stabilization::Bool = true    # free_surface_stab
    fssa_theta::Float64 = 0.5                  # theta_FSSA
    fssa_legacy::Bool = false                  # new: true reproduces the term of the C++ code (see docs)
    fssa_legacy_gravity_unit::Float64 = 1.0    # new: unit of g in that term (1/gravity with nondimensionalization)
    use_viscosity_harmonic_mean::Bool = false      # visc_harmonic_mean
    velocity_bc_top_normal::Bool = true        # bcv_top_normal   (true = fixed)
    velocity_bc_top_tangential::Bool = false   # bcv_top_slip
    velocity_bc_bottom_normal::Bool = true     # bcv_bot_normal
    velocity_bc_bottom_tangential::Bool = false # bcv_bot_slip
    velocity_bc_left_normal::Bool = true       # bcv_left_normal
    velocity_bc_left_tangential::Bool = false  # bcv_left_slip
    velocity_bc_right_normal::Bool = true      # bcv_right_normal
    velocity_bc_right_tangential::Bool = false # bcv_right_slip
    velocity_bc_front_normal::Bool = true      # bcv_front_normal (3D)
    velocity_bc_front_tangential::Bool = false # bcv_front_slip
    velocity_bc_back_normal::Bool = true       # bcv_back_normal
    velocity_bc_back_tangential::Bool = false  # bcv_back_slip
    # new: geometry of the domain. :cartesian (box) or :annulus (2D ring or ring segment in polar coordinates: the
    # cylindrical annulus, not the spherical annulus of Hernlund and Tackley, 2008). In the annulus the mesh is
    # logical: x is the arc length at the outer radius (0 to Lx) and z the radius minus the outer radius (-depth to
    # 0); the velocity components are tangential (u, increasing x) and radial (w)
    geometry::Symbol = :cartesian              # geometry
    outer_radius::Float64 = 6371.0e3           # outer_radius (m; annulus)
    remove_net_rotation::Bool = true           # remove_net_rotation (full annulus with free slip at top and bottom)
end
# ---- annulus ------------------------------------------------------------------------------------------
is_annulus(m::ModelParameters) = m.geometry === :annulus
"Angular span of the annulus (rad): the logical x is the arc length at the outer radius."
angular_span(m::ModelParameters) = m.Lx / m.outer_radius
"Full ring (360 degrees, periodic in x)."
full_annulus(m::ModelParameters) = is_annulus(m) && isapprox(angular_span(m), 2pi; rtol = 1e-9)
"Radius of the logical z (z from -depth to 0)."
node_radius(m::ModelParameters, z) = m.outer_radius + z
inner_radius(m::ModelParameters) = m.outer_radius - m.domain_depth
"""
Factor from the physical tangential velocity (or derivative) to the logical x: dx/dt = metric_x * u, with
metric_x = R_outer / r in the annulus and 1 in a box.
"""
metric_x(m::ModelParameters, z) = is_annulus(m) ? m.outer_radius / (m.outer_radius + z) : 1.0
"1/r of the curvature terms of the strain rate and of the divergence (0 in a box)."
inverse_radius(m::ModelParameters, z) = is_annulus(m) ? 1 / (m.outer_radius + z) : 0.0
"""
Physical position (X, Z) of the logical (x, z): the angle from the vertical axis is theta = (x - Lx/2)/R_outer (the
middle of the domain at the top), X = r sin(theta) and Z = r cos(theta) - R_outer (0 at the top of the middle).
"""
function physical_coordinates(m::ModelParameters, x, z)
    is_annulus(m) || return (x, z)
    t = (x - m.Lx / 2) / m.outer_radius; r = node_radius(m, z)
    return r * sin(t), r * cos(t) - m.outer_radius
end
"""
Key of the element matrices: (dx, dz) in a box; (dx, dz, z of the bottom) in the annulus, where the matrices depend
on the radius (they do not depend on the angle, the components being tangential and radial).
"""
element_shape(m::ModelParameters, ei, ek) = (element_dx(m, ei), element_dz(m, ek), is_annulus(m) ? node_z(m, ek) : 0.0)
"Physical length of the element in x at its middle (arc length in the annulus)."
element_arc_dx(m::ModelParameters, ei, ek) = element_dx(m, ei) / metric_x(m, node_z(m, ek) + element_dz(m, ek) / 2)

# ---- geometry of the mesh ----------------------------------------------------------------------------
# A uniform mesh (the C++ code) uses the constant element sizes; a refined mesh (x_nodes, y_nodes, z_nodes) the
# coordinates of its nodes. element_size_* is the constant size and stops in a direction that is refined, so that
# no code assumes a uniform mesh by mistake; the functions below work for both.
uniform_x(m::ModelParameters) = isempty(m.x_nodes)
uniform_y(m::ModelParameters) = isempty(m.y_nodes)
uniform_z(m::ModelParameters) = isempty(m.z_nodes)
uniform_mesh(m::ModelParameters) = uniform_x(m) && uniform_y(m) && uniform_z(m)
element_size_x(m::ModelParameters) = (uniform_x(m) || refined_error("x"); m.Lx / (m.Nx - 1))            # dx_const
element_size_y(m::ModelParameters) = (uniform_y(m) || refined_error("y"); m.Ly / (m.Ny - 1))            # dy_const
element_size_z(m::ModelParameters) = (uniform_z(m) || refined_error("z"); m.domain_depth / (m.Nz - 1))  # dz_const
refined_error(d) = error("internal: constant element size asked in the refined direction $d")

"Coordinate of the node i (0-based) in x, y or z (z from -depth to 0)."
node_x(m::ModelParameters, i) = uniform_x(m) ? i * element_size_x(m) : m.x_nodes[i+1]
node_y(m::ModelParameters, j) = uniform_y(m) ? j * element_size_y(m) : m.y_nodes[j+1]
node_z(m::ModelParameters, k) = uniform_z(m) ? -m.domain_depth + k * element_size_z(m) : m.z_nodes[k+1]
"Size of the element i (0-based) in x, y or z."
element_dx(m::ModelParameters, i) = uniform_x(m) ? element_size_x(m) : m.x_nodes[i+2] - m.x_nodes[i+1]
element_dy(m::ModelParameters, j) = uniform_y(m) ? element_size_y(m) : m.y_nodes[j+2] - m.y_nodes[j+1]
element_dz(m::ModelParameters, k) = uniform_z(m) ? element_size_z(m) : m.z_nodes[k+2] - m.z_nodes[k+1]
"Smallest element in x, y or z."
min_element_dx(m::ModelParameters) = uniform_x(m) ? element_size_x(m) : minimum(diff(m.x_nodes))
min_element_dy(m::ModelParameters) = uniform_y(m) ? element_size_y(m) : minimum(diff(m.y_nodes))
min_element_dz(m::ModelParameters) = uniform_z(m) ? element_size_z(m) : minimum(diff(m.z_nodes))

"""
Element (0-based, kept in the mesh) of the coordinate and position inside it (0 to 1 inside). In a uniform direction
the arithmetic is that of the C++ code (trunc(x / dx)); in a refined one, a binary search.
"""
function locate_x(m::ModelParameters, x)
    if uniform_x(m)
        dx = element_size_x(m); i = clamp(trunc(Int, x / dx), 0, m.Nx - 2)
        return i, x / dx - i
    end
    i = clamp(searchsortedlast(m.x_nodes, x) - 1, 0, m.Nx - 2)
    return i, (x - m.x_nodes[i+1]) / (m.x_nodes[i+2] - m.x_nodes[i+1])
end
function locate_y(m::ModelParameters, y)
    if uniform_y(m)
        dy = element_size_y(m); j = clamp(trunc(Int, y / dy), 0, m.Ny - 2)
        return j, y / dy - j
    end
    j = clamp(searchsortedlast(m.y_nodes, y) - 1, 0, m.Ny - 2)
    return j, (y - m.y_nodes[j+1]) / (m.y_nodes[j+2] - m.y_nodes[j+1])
end
function locate_z(m::ModelParameters, z)                           # z from -depth to 0
    if uniform_z(m)
        dz = element_size_z(m); k = clamp(trunc(Int, (z + m.domain_depth) / dz), 0, m.Nz - 2)
        return k, (z + m.domain_depth) / dz - k
    end
    k = clamp(searchsortedlast(m.z_nodes, z) - 1, 0, m.Nz - 2)
    return k, (z - m.z_nodes[k+1]) / (m.z_nodes[k+2] - m.z_nodes[k+1])
end

"""
Element of a point for the location of the particles (owned_cell): trunc(x / dx) in a uniform direction, as in the
C++ code (a point outside the mesh gives an element outside it); in a refined one, the element of the binary search.
"""
element_index_x(m::ModelParameters, x) = uniform_x(m) ? trunc(Int, x / element_size_x(m)) :
    (x >= m.Lx ? m.Nx - 1 : searchsortedlast(m.x_nodes, x) - 1)
element_index_y(m::ModelParameters, y) = uniform_y(m) ? trunc(Int, y / element_size_y(m)) :
    (y >= m.Ly ? m.Ny - 1 : searchsortedlast(m.y_nodes, y) - 1)
element_index_z(m::ModelParameters, z) = uniform_z(m) ? trunc(Int, (z + m.domain_depth) / element_size_z(m)) :
    (z >= 0 ? m.Nz - 1 : searchsortedlast(m.z_nodes, z) - 1)

"Nodes along x (0 to Lx), y (0 to Ly) and z (-depth to 0), for the outputs."
x_coordinates(m::ModelParameters) = uniform_x(m) ? range(0, m.Lx, length = m.Nx) : m.x_nodes
y_coordinates(m::ModelParameters) = uniform_y(m) ? range(0, m.Ly, length = m.Ny) : m.y_nodes
z_coordinates(m::ModelParameters) = uniform_z(m) ? range(-m.domain_depth, 0, length = m.Nz) : m.z_nodes
particles_per_element(m::ModelParameters) =                       # particles_per_ele
    m.particles_per_element_x * m.particles_per_element_z * (m.dimensions == 3 ? m.particles_per_element_y : 1)
stencil_width(m::ModelParameters) = m.periodic_boundary ? 2 : 1   # stencil_width (create_veloc)
