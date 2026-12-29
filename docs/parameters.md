# Input files and parameters

mandyocjll reads the input files of Mandyoc. Keys of `param.txt` that it does not use are ignored; keys of features
that change the result and have not been ported stop the run with the list of them. The C++ code stops at keys it
does not know, such as `fssa_legacy`: remove them before running the same folder with Mandyoc.

## Files

| File | When | |
|---|---|---|
| `param.txt` | always | `key = value`; `#` starts a comment |
| `interfaces.txt` | always (`interfaces_from_ascii = True` is required) | layer properties and the depth of each interface at each x node |
| `input_temperature_0.txt` | `temperature_from_ascii = True` | otherwise `T_initial` 0 or 1 |
| `input_velocity_0.txt` | `velocity_from_ascii = True` | initial velocity and the values of the fixed boundaries |
| `bcv_0.txt` | `bcv_extern = True` | mask of the velocity: 1 = free, 0 = fixed (per node and component) |
| `scale_bcv.txt` | `variable_bcv = True` | number of changes, then `time [Myr] factor` per line: the boundary velocity is multiplied by the factor once the end of a step passes that time |

The ASCII fields have 4 header lines and one value per line, x varying fastest (velocity: `vx`, `vz` per node).

## interfaces.txt

Rows `C`, `rho`, `H`, `A`, `n`, `Q`, `V` (required) and `cohesion_min`, `cohesion_max`, `friction_angle_min`,
`friction_angle_max` (degrees), `weakening_seed` and `k` (thermal diffusivity per layer), with one column per layer
from the bottom. Then one line per x node with the depth of each interface. The number of lines must be `nx`.

Two optional rows (2D only) make the density of a layer depend on its temperature and pressure, as in the branch
`metamorphism` of mandyoc_jpm; see [Metamorphic reactions](#metamorphic-reactions).

## param.txt

Read by mandyocjll (C++ names; the Julia names are in `src/parameters.jl` and in `rename_table.csv`):

| Group | Keys |
|---|---|
| Mesh | `dimensions` (2, 3), `nx`, `ny` (3D), `nz`, `lx`, `ly` (3D), `lz`, `periodic_boundary` (periodic in x; in 3D new), `mesh_from_ascii` (new: refined mesh, below) |
| Geometry (new) | `geometry` (`cartesian`, `annulus`), `outer_radius` (m, default 6371e3), `angular_span` (degrees; sets `lx` = arc length at the outer radius; 360 = full ring, periodic), `remove_net_rotation` (default true; full ring with free slip top and bottom). See [Annulus geometry](#annulus-geometry) |
| Particles | `particles_per_element`, `particles_perturb_factor`, `random_initial_strain` |
| Time | `step_max`, `time_max`, `dt_max`, `sub_division_time_step`, `step_print`, `initial_print_step`, `initial_print_max_time` |
| Stokes solver | `solver` (direct: MUMPS; iterative), `rtol`, `denok`, `Xi_min`, `non_linear_method`, `initial_dynamic_range`, `free_surface_stab`, `theta_FSSA`, `fssa_legacy` |
| Rheology | `rheology_model` (0-10, 19, 70), `viscosity_reference`, `viscosity_max`, `viscosity_min`, `viscosity_mean_method`, `viscosity_dependence`, `pressure_const`, `plasticity`, `weakening_min`, `weakening_max`, `geoq`, `geoq_fac`, `viscosity_per_element` (must be `constant`), `sticky_blanket_air`, `air_threshold_density`, `strain_healing`, `A_healing`, `k_healing`, `T0_healing` |
| Thermal | `temperature_difference`, `thermal_diffusivity_coefficient`, `thermal_expansion_coefficient`, `gravity_acceleration`, `density_mantle`, `heat_capacity`, `radiogenic_component`, `adiabatic_component`, `shear_heating`, `Xi_shear`, `basal_heat`, `high_kappa_in_asthenosphere`, `T_initial` (0, 1) |
| Boundaries | `top_/bot_/left_/right_temperature`, `top_/bot_/left_/right_normal_velocity`, `..._tangential_velocity`; in 3D also `front_/back_temperature` and `front_/back_normal_velocity`, `..._tangential_velocity` (as in the C++ code, `front` is y = 0 for the temperature and y = Ly for the velocity, bug 30) |
| Inputs | `interfaces_from_ascii`, `temperature_from_ascii`, `velocity_from_ascii`, `bcv_extern`, `variable_bcv`, `multi_velocity` (`multi_veloc.txt` and `input_velocity_<n>.txt`) |
| Surface | `sp_surface_tracking`, `sp_surface_processes`, `sp_mode` (`diffusion`, `sedimentation_only`, `sedimentation_rate_limited`, `theunissen_sedimentation`, `fastscape`), `sp_d_c`, `surface_particles_per_element`, `sea_level`, `a2l`, `sp_continental_slope`, `sp_sediment_strain`, `variable_base_level` |
| FastScape (`sp_mode = fastscape`, new) | `fastscape_kf`, `fastscape_kfsed`, `fastscape_m`, `fastscape_n`, `fastscape_kd`, `fastscape_kdsed`, `fastscape_g`, `fastscape_gsed`, `fastscape_p`, `fastscape_boundary`, `fastscape_dt_max`, `fastscape_strip_width` and `fastscape_dx` (2D), `fastscape_marine` and its parameters (table below) |
| Magmatism | `magmatism`, `magmatism_extraction` (needs the surface tracking), `magmatic_layer`, `magmatism_Ts0`, `magmatism_dTdP`, `magmatism_dTdX`, `magmatism_dS` |
| Oceanic crust (new) | `oceanic_crust`, `oceanic_crust_layer`, `oceanic_crust_sources`, `oceanic_crust_max_thickness`, `oceanic_crust_ridge_depth`, `oceanic_mantle_layer`, `oceanic_mantle_min_melt`; see [New oceanic crust](#new-oceanic-crust-at-the-ridges) |
| Mantle transition (new) | `mantle_transition`, `mantle_transition_depth`, `mantle_transition_upper`, `mantle_transition_lower`; see [Mantle that crosses the 660 km](#mantle-that-crosses-the-660-km) |
| Outputs | `print_step_files` (particle trajectories), `export_lithology`, `export_thermal_diffusivity` |
| Checkpoints (new) | `snapshot_interval` (years between checkpoints; 0, the default: none), `snapshot_files` (checkpoints kept, default 2); the names of the branch `wip_feat_restart` of the C++ code |

`fssa_legacy` is new: `True` reproduces the free surface stabilization term of the C++ code (see
[numerics.md](numerics.md)). With `viscosity_max = viscosity_min`, the maximum is raised by 0.01%, as in the C++ code.
`viscosity_per_element` must be `constant`: `variable`, the default of the C++ code, is no longer available there
(it stops the run), so a `param.txt` without this key stops both codes. Rheologies 9 and 19 with `non_linear_method = off` stop the run, unless the viscosity is constant
(`viscosity_max = viscosity_min`): the C++ code silently uses the minimum viscosity (bug 12).
`nondimensionalization = True` is accepted, but the equations are solved in SI units (the same solution; the C++
code mixes units in the time step, `time_max` and the input files with times, bug 27): the outputs are in SI units,
the scales are written to `dimensional_convertion.txt`, and `denok`, given in the units of the C++ run, is converted.
`denok` is an absolute bound (bug 28): in SI units use about 1e-14 in 2D, as tapIOca does (a warning is printed above
1e-10). In 3D the residual has one more length (m3/s), so the same strictness is about 1e-14 times the square of the
element size (a warning is printed above 1e-10 times the square of the smallest dz). The conversion of
`nondimensionalization = True` uses veloc0·h0 in 2D and veloc0·h0² in 3D.
`magmatism_dS` is used both in the melting and in the latent heat; the C++ code uses 400 in the latent heat (bug 23).

`dt_legacy` is new (benchmark_annulus branch): `True` reproduces the time step of the C++ code, which divides by the element size along
the component of the other velocity extreme (bug 36 of `docs/bugs_mandyoc_cpp`). Uniform meshes only; for comparisons with Mandyoc
when the CFL condition limits the step.

## Metamorphic reactions

Rows of `interfaces.txt` with one value per layer (2D, box or annulus). A layer uses one of them, or none (0):

- `rho_eclogite`: density after the transformation to eclogite. The density goes linearly from `rho` to `rho_eclogite` as the
  pressure crosses the line `P = eclogite_pressure + eclogite_clapeyron (T - eclogite_temperature)`.
- `density_table`: number N of the table of the layer, read from `density_table_N.txt`. After the comments (`#`), the first
  line has `nT nP Tmin Tmax Pmin Pmax` (oC and Pa); each of the next nT x nP lines, T varying faster, starts with the density
  of the rock **minus the density of the mantle at the same T and P** (kg/m3), and other columns are ignored. The density of the
  layer is this difference plus `density_table_reference`, and it receives the thermal expansion as the other layers. Outside the
  table, the value at its border. The tables can be computed with MAGEMin (`MAGEMin_C`), and are the same as those of the C++ code.
- `entropy_table`: only with `latent_heat = on`; number N of the table of the layer (0: no latent heat), read from
  `entropy_table_N.txt`: the entropy of the reactions in J/kg/K, in the format of the density tables (only its variation matters).
  For a phase transition with Clapeyron slope g and density increase drho, it is `-g drho / rho^2` times the fraction transformed.
  It can be used with `density_table`; a layer with `rho_eclogite` does not need it (the entropy comes from the slope of the line).

| Key of `param.txt` | Default | |
|---|---|---|
| `latent_heat` | off | latent heat of the reactions in the temperature |
| `eclogite_temperature_min` | 400 | oC; below it the rock does not react (both rows) |
| `eclogite_pressure`, `eclogite_temperature` | 1.5e9, 600 | point of the line, with half of the rock transformed (Pa, oC) |
| `eclogite_clapeyron` | 1.5e6 | slope of the line (Pa/K) |
| `eclogite_pressure_width` | 0.5e9 | width of the transformation (Pa) |
| `density_table_reference` | `density_mantle` | density of the mantle for the tables (kg/m3) |

The density is a function of the local T and P: the reactions are reversible, and change only the density and, with `latent_heat = on`,
the temperature (no volume change, water or change of rheology). The entropy S(T, P) of the reactions gives an effective heat capacity
and a term similar to the adiabatic heating: `(cp + T dS/dT) DT/Dt = ... - T dS/dP DP/Dt`, with `DP/Dt = -rho g w`.

## Refined mesh

`mesh_from_ascii = True` (new) reads the nodes of a mesh refined in x, z (and y in 3D) from `x_nodes.txt`,
`z_nodes.txt` (and `y_nodes.txt`): one coordinate (m) per line, increasing, x from 0 to `lx`, z from `-lz` to 0
(as the z of the outputs), y from 0 to `ly`. A missing file keeps that direction uniform. The numbers of lines must
be `nx`, `nz` and `ny`, and the inputs on the nodes (`interfaces.txt`, `input_temperature_0.txt`,
`input_velocity_0.txt`, `bcv_0.txt`) are given on these nodes, in the same order as in a uniform mesh.

The mesh stays structured (a grid of rows and columns): refining a zone in x refines the whole column of elements,
and in z the whole row; outside the zones the elements are elongated. `tools/refined_mesh.py` builds the nodes
from zones (`--x x1 x2 dx`, `--z z1 z2 dz`, the spacing growing by 10% per element between a zone and the coarse
spacing) and writes a uniform scenario on them. The Mandyoc of C++ has no refined mesh.

## New oceanic crust at the ridges

`oceanic_crust = on` (2D, box or annulus; the same in the branch `oceanic_crust` of the C++ code) makes oceanic crust wherever the
mantle melts, at any number of ridges at the same time. At the end of each step:

1. the particles of the mantle keep the melt fraction `F` that they have already given (0 at the start). Those above the solidus
   `Ts = magmatism_Ts0 + magmatism_dTdP density_mantle g z + magmatism_dTdX F` melt until they reach it:
   `dF = (T - Ts)/(L + magmatism_dTdX)`, with `L = (T + 273) magmatism_dS/heat_capacity`;
2. the latent heat `L dF` is taken from the temperature of the nodes, once for each increment of melt. The mantle that cools
   keeps its `F` and does not freeze again;
3. the thickness of the crust of each column of nodes is the integral of `F` over the depth (at most
   `oceanic_crust_max_thickness`), if the mantle is still above the solidus shallower than `oceanic_crust_ridge_depth`;
4. the particles of the layers `oceanic_crust_sources` shallower than this thickness become `oceanic_crust_layer`.

Where the mantle does not melt nothing changes. The melt of the particles is saved in the checkpoints. The surface tracking is not
needed (the surface of the rock comes from the volume of air of each column). It cannot be used with `magmatism = on`, which would
take the latent heat twice: it only shares its solidus.

| Key | Default | Meaning |
|---|---|---|
| `oceanic_crust` | off | makes the new crust |
| `oceanic_crust_layer` | - | layer of the new crust; the new particles take its `weakening_seed` as strain (0 if there is none) |
| `oceanic_crust_sources` | - | mantle layers that melt, separated by commas without spaces (`0,1,4`) |
| `oceanic_crust_max_thickness` | 30e3 | limit of the thickness (m) |
| `oceanic_crust_ridge_depth` | 30e3 | a column is a ridge if the mantle still melts above this depth (m); the melt under a thicker plate, e.g. of a plume, makes no crust |
| `oceanic_mantle_layer` | -1 | layer of the residual mantle: the sources that gave more melt than `oceanic_mantle_min_melt` become this layer; -1: they keep theirs |
| `oceanic_mantle_min_melt` | 0.05 | melt fraction of the residual mantle |

The heat that the melt carries to the crust and releases when it freezes is not returned to the model (it is taken as lost to the
sea water), the volume is conserved but not the mass (the crust has another density), and the crust that sinks into the mantle stays crust. The crust needs at least two elements in its thickness.

## Mantle that crosses the 660 km

A layer keeps its rheology wherever its particles go: without this option the lower mantle that rises to a ridge still flows as lower
mantle. With `mantle_transition = on` (2D and 3D, box or annulus; not in the C++ code), at the end of each step the particles of
`mantle_transition_lower` above the transition become the first layer of `mantle_transition_upper`, and those of the layers of
`mantle_transition_upper` below it become `mantle_transition_lower`. The strain and the melt fraction of the particles do not change.

| Key | Default | Meaning |
|---|---|---|
| `mantle_transition` | off | exchanges the layers |
| `mantle_transition_depth` | 660e3 | depth in m below the **top of the model**, as in `interfaces.txt`: with 60 km of air, 720e3 is 660 km below the surface |
| `mantle_transition_upper` | - | layers of the upper mantle, separated by commas without spaces (`1,4`) |
| `mantle_transition_lower` | 0 | layer of the lower mantle |

The transition is at a constant depth: its deflection with the temperature is not included. Only the layer changes, so the buoyancy and
the latent heat of the phase change still come from the density tables; if the two layers have different densities or heat production,
the exchange also changes the mass and the heat of the model. The layers that are not in the lists (e.g. the subducted crust) never change.

## Erosion and sedimentation with FastScape

`sp_mode = fastscape` (not in the C++ code) couples the surface with FastScapeLib (Braun & Willett, 2013; Yuan et
al., 2019): stream power erosion, hillslope diffusion and, with `fastscape_marine = True`, marine transport and
deposition. It needs `sp_surface_processes = True` and `sediment_layers.txt`, as the other modes: the eroded rock
becomes air and the air below the new surface becomes the active sediment layer. The units are those of FastScape
(m and years). See [numerics.md](numerics.md#erosion-and-sedimentation-with-fastscape) for the coupling.

| Key | Default | Meaning |
|---|---|---|
| `fastscape_kf` | 1e-5 | stream power coefficient of the bedrock (m^(1-2m)/yr) |
| `fastscape_kfsed` | `fastscape_kf` | the same for the sediments |
| `fastscape_m`, `fastscape_n` | 0.4, 1 | exponents of the drainage area and of the slope |
| `fastscape_kd` | 1e-2 | hillslope diffusivity of the bedrock (m2/yr) |
| `fastscape_kdsed` | `fastscape_kd` | the same for the sediments |
| `fastscape_g`, `fastscape_gsed` | 1, `fastscape_g` | fluvial deposition coefficients of the bedrock and of the sediments (0: no deposition) |
| `fastscape_p` | -2 | exponent of the multiple flow direction; below -1.5, single flow direction |
| `fastscape_boundary` | `0101` | the sides y = 0, x = Lx, y = Ly and x = 0 (order of FastScape): 1 is a fixed base level, 0 a free side (periodic when both opposite sides are 0). In 2D only the x sides count |
| `fastscape_dt_max` | 5000 | longest substep of FastScape (yr); with `fastscape_marine` also at most 0.25 dx² / max(`fastscape_kd_silt`, `fastscape_kd_sand`) |
| `fastscape_dx` | smallest element in x | 2D: spacing of the grid of FastScape in x (m); the height is interpolated between it and the surface points |
| `fastscape_strip_width` | 10000 | 2D: width of the river of the profile (m); the drainage area of a point is the length of the profile upstream times this width |
| `fastscape_marine` | False | marine transport below the sea level (`sea_level` above the mean height of the first quarter of the surface in x, as in the sedimentation modes) |
| `fastscape_porosity_silt`, `fastscape_porosity_sand` | 0.63, 0.49 | surface porosities |
| `fastscape_porosity_depth_silt`, `fastscape_porosity_depth_sand` | 1960, 3700 | e-folding depths of the porosity (m) |
| `fastscape_sand_ratio` | 0.5 | fraction of sand in the flux from the continent |
| `fastscape_mixed_layer` | 100 | thickness of the mixed layer at the sea floor (m) |
| `fastscape_kd_silt`, `fastscape_kd_sand` | 300, 500 | marine diffusivities (m2/yr) |

## Not ported yet

All the options above work in 2D and in 3D.

In 3D, these options are new (the 3D C++ code does not have them): `magmatism` (with the extraction to the surface),
`periodic_boundary`, the surface tracking and all the `sp_mode`, `T_initial` = 0 or 1 without
`temperature_from_ascii`, `export_lithology` and `print_step_files` (see [numerics.md](numerics.md#3d-features-not-in-the-c-code)).

Ignored on purpose: `binary_output`, `checkered` and `plot_sediment` (outputs are zarr), `external_heat`, `surface_velocity` and
`multigrid` and `aggradation_rate` (read but not used by the C++ code).

`RK4 = Runge-Kutta` (2D and 3D): one fourth-order Runge-Kutta step per time step instead of the 4 Euler substeps. The velocity
varies linearly in time from `Veloc` (t_n) to `Veloc_fut` (t_n+1), the stages that leave the domain are wrapped
(periodic) or stopped at the boundary, and they read the velocity of the advection mesh (stencil 2). T, P and the
strain rate are taken at the position at t_n, with the velocity at the middle of the step. In 2D the surface is
advected in the same way; in 3D the surface keeps its semi-Lagrangian scheme, over the whole step, with the velocity
at the middle of the step. Same scheme as `RK4` of mandyoc_jpm (branches `rk4` and `zarr_outputs`).

Not ported:
`T_initial` other than 0 and 1 (use `temperature_from_ascii`), `binary_output`, and the per-step
`step_*` text files (the trajectories are in `particles_trajectories.zarr`).

## Annulus geometry

`geometry = annulus` solves the 2D problem in a ring or in a segment of a ring (as StagYY does for the whole mantle),
with finite elements on the same logical mesh:

- `x` is the arc length measured at the outer radius (0 to `lx`) and `z = r - outer_radius` (`-lz` to 0), so the
  inner radius is `outer_radius - lz`. The angle is `theta = (x - lx/2)/outer_radius`.
- `u` is the tangential velocity (towards increasing `x`) and `w` the radial velocity (outwards); gravity is radial.
  Interfaces, temperature and particles are given in logical coordinates; the physical coordinates are
  `X = r sin(theta)`, `Z = r cos(theta) - outer_radius`. The zarr metadata has `geometry`, `outer_radius`,
  `inner_radius` and `angular_span_degrees` (see `examples/plot_annulus.py`).
- The elements are bilinear in (theta, r); the strain rate has the curvature terms `w/r` and `-u/r`, and the
  integrals have the weight `r/outer_radius`. Rigid rotation is free of stress.
- `angular_span = 360` gives the full ring, made periodic. With free slip at the top and the bottom the rigid rotation is
  a null mode: one node has `u = 0` and the net rotation is removed after each solve (`remove_net_rotation`).
- Surface (`sp_surface_tracking`, `sp_surface_processes`): the surface is a radial height `z_s(x)` over the arc at the
  outer radius, as in a box. Its points move with the velocity of the logical coordinates, `(u outer_radius/r, w)`,
  as the particles. The melt extraction (`magmatism_extraction`) weights the volume of melt by `r/outer_radius`; the
  Gaussian of the extrusion is along the arc. In the full ring the surface is periodic: the resampling and
  `sp_mode = diffusion` wrap around; `sedimentation_rate_limited` and `theunissen_sedimentation` (which start at the
  margins) and `fastscape` (FastScape needs a fixed base level; with all its boundaries cyclic it does not converge)
  stop with an error. In a segment everything works as in a box, FastScape included.
- Only in 2D. The 3D spherical shell needs another mesh (yin-yang or cubed sphere) and is not done.
- Tests: `test/test_annulus.jl` (manufactured solutions, order 2), `test/test_annulus_surface.jl` (surface advection,
  periodic diffusion, volume of melt). Example: `examples/annulus_mantle_convection`. Comparisons with the C++ code:
  `annulus_benchmarks/` of `jopmas/mandyoc_jpm` (branch `spherical_shell`).
