# Options of param.txt and rows of interfaces.txt that mandyocjll knows, to warn about the others (included by reader.jl).
# A new option goes in PARAMETER_KEYS; test/test_options.jl compares the list with the options read in src/.
const PARAMETER_KEYS = Set(split("""
    A_healing RK4 T0_healing T_initial Xi_min Xi_shear a2l adiabatic_component air_threshold_density angular_span
    back_normal_velocity back_tangential_velocity back_temperature basal_heat bcv_extern bot_normal_velocity
    bot_tangential_velocity bot_temperature continental_slope denok density_mantle density_table_reference
    dimensions dt_max eclogite_clapeyron eclogite_pressure eclogite_pressure_width eclogite_temperature
    eclogite_temperature_min export_lithology export_thermal_diffusivity fastscape_boundary fastscape_dt_max
    fastscape_dx fastscape_g fastscape_gsed fastscape_kd fastscape_kd_sand fastscape_kd_silt fastscape_kdsed
    fastscape_kf fastscape_kfsed fastscape_m fastscape_marine fastscape_mixed_layer fastscape_n fastscape_p
    fastscape_porosity_depth_sand fastscape_porosity_depth_silt fastscape_porosity_sand fastscape_porosity_silt
    fastscape_sand_ratio fastscape_strip_width free_surface_stab front_normal_velocity front_tangential_velocity
    front_temperature fssa_legacy geometry geoq geoq_fac gravity_acceleration heat_capacity
    high_kappa_in_asthenosphere initial_dynamic_range initial_print_max_time initial_print_step
    interfaces_from_ascii k_healing left_normal_velocity left_tangential_velocity left_temperature lx ly lz
    magmatic_layer magmatism magmatism_Ts0 magmatism_dS magmatism_dTdP magmatism_dTdX magmatism_extraction
    mesh_from_ascii multi_velocity netcdf_output non_linear_method nondimensionalization nx ny nz outer_radius
    particles_per_element particles_per_element_x particles_per_element_y particles_per_element_z
    particles_perturb_factor periodic_boundary plasticity pressure_const print_step_files radiogenic_component
    random_initial_strain remove_net_rotation rheology_model right_normal_velocity right_tangential_velocity
    right_temperature rtol sea_level shear_heating snapshot_files snapshot_interval solver sp_d_c sp_mode
    sp_surface_processes sp_surface_tracking step_max step_print sticky_blanket_air strain_healing strain_sed
    sub_division_time_step surface_particles_per_element temperature_difference temperature_from_ascii
    thermal_diffusivity_coefficient thermal_expansion_coefficient theta_FSSA time_max top_normal_velocity
    top_tangential_velocity top_temperature variable_base_level variable_bcv velocity_from_ascii
    viscosity_dependence viscosity_max viscosity_mean_method viscosity_min viscosity_per_element viscosity_reference
    weakening_max weakening_min winkler_delta_rho winkler_foundation winkler_theta
    """))
"Options of the C++ code (or of one of its branches) without effect here."
const UNUSED_CPP_KEYS = Set(split("""
    K_fluvial aggradation_rate binary_output checkered climate_change_from_ascii diffusivity0_scaled external_heat
    g0_scaled h0_scaled m_fluvial multigrid n_interfaces plot_sediment precipitation_profile_from_ascii rho0_scaled
    sp_dt surface_velocity temperature0_scaled visc0_scaled zarr_output
    """))
const INTERFACE_KEYS = Set(split("C rho H A n Q V cohesion_min cohesion_max friction_angle_min friction_angle_max weakening_seed k
    rho_eclogite density_table"))

"Names of the rows of properties of interfaces.txt."
interface_keys(file) = [first(split(l)) for l in eachline(file) if occursin(r"^\s*\p{L}", l)]

"""
Says which options of param.txt (`d`) and rows of interfaces.txt (`rows`) are ignored: unknown names, probably misspelled or of
another version, and options of the C++ code without effect here, unless they are off (n_interfaces is in every file: here the number comes
from interfaces.txt). The run goes on.
"""
function report_ignored_options(d, rows, say)
    unknown = sort!([k for k in keys(d) if !(k in PARAMETER_KEYS || k in UNUSED_CPP_KEYS)])
    isempty(unknown) || say("warning: unknown options of param.txt, ignored: ", join(unknown, ", "))
    unknown_rows = sort!(unique(k for k in rows if !(k in INTERFACE_KEYS)))
    isempty(unknown_rows) || say("warning: unknown rows of interfaces.txt, ignored: ", join(unknown_rows, ", "))
    off(v) = lowercase(v) in ("false", "off", "none") || tryparse(Float64, v) == 0
    unused = sort!([k for k in keys(d) if k in UNUSED_CPP_KEYS && k != "n_interfaces" && !off(d[k])])
    isempty(unused) || say("options of the C++ code without effect here: ", join(unused, ", "))
    return unknown, unknown_rows, unused
end
