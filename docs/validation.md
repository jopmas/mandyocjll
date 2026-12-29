# Validation

All results below were obtained on macOS (arm64) with PETSc 3.24.5 and OpenMPI of the conda environment `tapioca`.
The C++ code is `ggciag/mandyoc` (commit `956af67`) or `mandyoc_jpm` (commit `64dc7d1`), built in temporary copies.

## Tests of the parts

Run in the folder of mandyocjll (`test/mpirun.jl N` starts N ranks with the MPI of MPI.jl):

```bash
julia --project=. test/mpirun.jl 1 shim closed      # particles: reference, run first
julia --project=. test/mpirun.jl 4 shim closed
julia --project=. test/mpirun.jl 4 native closed
julia --project=. test/mpirun.jl 1 shim periodic    # reference of the periodic case
julia --project=. test/mpirun.jl 4 shim periodic
julia --project=. test/mpirun.jl 4 test_thermal.jl
julia --project=. test/mpirun.jl 4 test_stokes.jl
julia --project=. test/mpirun.jl 4 test_open_boundary.jl shim
julia --project=. test/mpirun.jl 4 test_particle_control.jl native
julia --project=. test/mpirun.jl 4 test_thermal3d.jl
julia --project=. test/mpirun.jl 4 test_stokes3d.jl
julia --project=. test/mpirun.jl 4 test_surface.jl
julia --project=. test/mpirun.jl 4 test_refined_mesh.jl
julia --project=. test/test_runge_kutta_4.jl
julia --project=. test/test_metamorphism.jl
julia --project=. test/mpirun.jl 2 test_oceanic_crust.jl
julia --project=. test/mpirun.jl 2 test_mantle_transition.jl
julia --project=. test/test_rheology.jl <mandyoc>/src <petsc>/include
julia --project=. test/mpirun.jl 1 van_keken.jl 81 6 300
```

Each test prints `RESULT OK` or `RESULT FAIL`:

| Test | What it checks | Result |
|---|---|---|
| `test_particle_swarm.jl` (default of `mpirun.jl`) | migration of 243,000 particles between ranks, closed and periodic, with the shim and the native location | same particles and positions with 1, 2, 4 and 6 ranks |
| `test_thermal.jl` | transient diffusion (order 2), two layers and radiogenic heating (steady state), advection-diffusion, periodic | errors 1e-10 or analytical order |
| `test_stokes.jl` | two-layer Couette flow, closed and periodic; effective weight of the FSSA | 1e-14; FSSA as intended and as in C++ |
| `test_open_boundary.jl` | particles leaving at an open boundary | exact count, positions 1e-10 m |
| `test_particle_control.jl` | particles per element and layers after adding and removing | within the limits, same hash for any number of ranks |
| `test_refined_mesh.jl` | refined meshes: transient diffusion and the free-slip mode on meshes stretched in x and z (spacing varying by 3), two-layer heat conduction and Couette flow on a mesh with a refined zone (interface at a node), particles on a mesh refined in x and z | order 2 (errors 2.29, 0.571, 0.143 and 0.0171, 0.00427, 0.00107); 2e-11 and 2e-14 (exact at the nodes); all particles in their element and rank, with 1 and 4 ranks |
| `test_surface.jl` | surface moved by a prescribed velocity (uniform horizontal, vertical varying in x and y) in 2D and 3D, against the exact height; steady river profile of FastScape with uniform uplift, in the 2D strip and on a 3D grid, against the exact discrete profile | surface within 30 m of an uplift of 3 km (interpolation in space), the same in 2D and 3D and with 1, 2 and 4 ranks; river profile 5e-15 |
| `test_runge_kutta_4.jl` | one RK4 step of a rigid rotation whose angular velocity grows linearly in time, in 2D and 3D (no PETSc) | error order 5.04 for one step (global order 4); Euler 2.00 |
| `test_rheology.jl` | viscosity of the 13 rheologies against the C++ function (compiled from the Mandyoc source) | 1e-14 |
| `test_metamorphism.jl` | density of the line of eclogite and of a density table against the exact values; reader and its error messages (serial) | exact to rounding |
| `test_oceanic_crust.jl` | thickness of the new oceanic crust against the integral of the melt fraction (uniform and refined mesh); latent heat of the melting (heat balance, final temperature, independence of the number of steps); particles converted at two ridges and at the seam of the full ring; residual mantle; surface with relief; messages | thickness within 0.05%; no wrong particle with 1, 2 and 4 ranks |
| `test_mantle_transition.jl` | particles exchanged against those counted on each side of the transition, in 2D, 3D and in the full ring; layers that must not change; a blob carried across the transition and back; a second exchange changes nothing; messages and reader | the same particles with 1, 2 and 3 ranks; no particle on the wrong side |
| `van_keken.jl` | van Keken et al. (1997), case 1a | vrms peak 0.003103 (C++: 0.003111) |

## Comparisons with the C++ code

Thermal step of a rift (201 × 51 nodes, with advection, radiogenic and adiabatic heating): maximum difference
1e-9 °C for changes of 7 °C. One Stokes solve (van Keken, 81 × 81, `fssa_legacy = True`): 1e-13 without FSSA, 1e-11
with it. The full model (`test/compare_cpp_model.jl`, relative L2 norm):

| Case | Step | Velocity | log10 viscosity | Temperature |
|---|:-:|:-:|:-:|:-:|
| viscoplastic rift (201 × 51) | 3 | 2.8e-8 | 1.3e-8 | 8.1e-12 |
| slab, power law (101 × 61) | 4 | 4.3e-7 | 6.1e-9 | - |
| slab, with particle control | 6 | 3.1e-7 | strain 6.9e-6 | - |
| rift, with particle control | 30 | 8.0e-7 | strain 1.4e-6 | - |

The rift gives the same result with 1 and 4 ranks.

Metamorphic reactions: the tests `eclogite_box` and `density_table_box` of the branch `metamorphism` of mandyoc_jpm (41 × 31, periodic,
2 steps, no perturbation of the particles) give the density within 0.005 kg/m3 (the resolution of the text files of the C++ code) and
the velocity within 1.3e-6 (relative L2 norm), as `periodic_box`, without reactions; 1, 2 and 4 ranks differ by less than 1e-7.
A slab of 150 km in an annulus of 90 degrees (401 × 148, 60 Myr, crust with a MAGEMin table) subducts in both codes: the tip of the cold
anomaly is at 421 km at 27 Myr in both, and at 60 Myr at 1164 km in C++ and at 1244 and 1044 km in Julia with two random draws of the
particles. The draw changes with the version of Julia (`hash`), so compare runs made with the same version.

## Examples of Mandyoc

Short runs of the examples in `examples/`:

| Example | Comparison | Result |
|---|---|---|
| `two_layers_with_variable_conductivity` | analytical steady state after 10,000 steps | max. error 0.87 °C of 700 °C |
| `variable_velocity_field` | C++ with the same inputs, 3 steps across a reversal of `scale_bcv.txt` (4 ranks, `fssa_legacy`, no perturbation of the particles) | velocity 1.4e-6, temperature 2.2e-6 |
| `punch` | C++ and the reference output of the tests of Mandyoc (`tests/data/punch`) | velocity 6.3e-4 (C++), 9.6e-4 (reference); C++ vs reference: 4.1e-4 |
| `continental_rift` from its SVG (161 × 31) with `strain_healing` | C++, 4 steps, 2 ranks | velocity 4e-6, strain 2e-6 |
| `continental_rift` from its SVG (161 × 31) with `shear_heating`, `Xi_shear = 5` | C++, 4 steps, 2 ranks | heat 1.6e-5, temperature 2.1e-6 |
| `vanKeken1997_case1a`, `Crameri2012_case2`, `continental_rift`, `slab_detachment` | run, plots | no comparison yet beyond the tests above |
| `continental_rift_with_surface_processes` from its SVG (161 × 31), each `sp_mode` | C++, 3 steps, 1 rank (Julia also with 4 ranks) | surface within 0.12 m (the C++ text files have 0.1 m resolution), density 3.5e-7, strain 1.1e-6 |
| `rifting_sedimentation` from its SVG (121 × 41) with `magmatism`, solidus lowered to melt from the start | C++, 5 steps, 1 rank, with and without extraction (Julia also with 4 ranks) | Phi 1.2e-5, depletion 1e-6, temperature 2e-6, same extracted volume and position; see the bugs document |
| `continental_rift_with_surface_processes` (161 × 31) with `multi_velocity` (velocity reversed and doubled at 15 kyr) | C++, 4 steps, 1 rank | velocity 8.8e-6, temperature 2.0e-6, strain 2.7e-6 |
| the same with `basal_heat = 0.03` W/m2 | C++, 4 steps, 1 rank | temperature 2.0e-6 (bottom row 72.7 K above the next one in both), velocity 3.6e-6 |
| `continental_rift_non_dimensional/model2` in 3D (41 × 5 × 11, SI units) | C++, 3 steps, 1 and 2 ranks (`fssa_legacy`) | velocity 1.2e-6, temperature 2.2e-6, strain 1.2e-6; 30 steps with particle addition and removal: velocity 1e-3, strain 2e-2 (different random choices); Julia identical with 1 and 4 ranks |
| `continental_rift_non_dimensional/model1` (161 × 31), `nondimensionalization = True` | C++ in the nondimensional mode, 4 steps, 1 rank, fields converted with the scales (`fssa_legacy`, large `dt_max`, no random strain) | velocity 6.9e-5, temperature 2.2e-5, pressure 7.7e-7; without the option, the Julia solution is identical |
| annulus, `nondimensionalization = True`: full ring with convection (Davies 2.2, 193 × 33, 60 steps) and 30 degree segment with rheology 19, magmatism, surface diffusion, shear heating and `k` per layer (159 × 71) | the same in SI units (2 ranks), and C++ with bug 27 fixed | Julia: temperature identical, velocity 2e-14 (ring, step 60) and 9e-12 (segment, step 2); C++ × Julia, both nondimensional: velocity 3e-14 in the ring |

The punch does not converge in either code: the nonlinear iterations stop at 700 with `Xi` around 1e-8 (C++: 8e-9),
above `Xi_min = 1e-12`, so the differences are at the level of the last iterations.

## Outputs

The zarr stores were read with the official `zarr` 3.4.2 and xarray, and `tools/zarr2nc.py` gives the same values
as the NetCDF files written by tapIOca from the text outputs. The compiled image gives the same results as the
uncompiled code (1e-11).

## Surface in 3D and FastScape (not in the C++ code)

Besides `test_surface.jl`, full runs:

- `continental_rift_with_surface_processes` from its SVG (10 km mesh, 20 Myr, 4 ranks) without surface processes,
  with `sp_mode = diffusion` and with `sp_mode = fastscape` (`fastscape_marine = True`): FastScape erodes the
  shoulders and fills the basin (figure in the handbook, `docs/apostila`). With the 6,401 surface points written by
  tapIOca (`surface_particles_per_element = 40`) the run took 663 s, against 402 s without surface processes. The
  explicit diffusion of Mandyoc with 40 points per element needs about 2e7 substeps per step (2 were used).
- The rift of `continental_rift_with_surface_processes` (161 × 31) extruded in y (161 × 3 × 31, free front and back
  faces), with surface tracking only, `diffusion` and `fastscape`: the runs end without errors; the 3D surface
  differs from the 2D one by about 25% of its change in 1 Myr, as the vertical velocity at the surface (10%,
  and 20% between the rows in y, from the random positions of the particles), so this is not a test of the surface.
- The 2D surface code is unchanged: without the compiled image, the outputs of a 2D run with `sp_mode = diffusion`
  are the same as those of the previous commit (to 1e-22 in the velocity). With the image the nonlinear iterations
  differ (rounding), as before.

## 3D features not in the C++ code

- `test_thermal3d.jl` and `test_stokes3d.jl` also test the periodic boundary: a wave advected once around the domain
  (order 2, the same errors as the 2D test), the two-layer Couette flow (1e-14) and a free-slip mode periodic in x
  (order 2), with 1, 3 and 4 ranks.
- Magmatism: `rifting_sedimentation` from its SVG (121 × 41, solidus lowered to melt from the start, extraction,
  `theunissen_sedimentation`) against its extrusion in y (121 × 3 × 41), 14 steps: Phi and depletion within 1%,
  temperature within 7e-4 (relative L2 norm, each row in y). The first extracted volume, per unit length in y, is
  5.71e9 m2 (5.72e9 m2 in 2D); the run was made with the C++ rule (sum on the nodes), which with 3 nodes in y gave
  3/2 of it, and the integral (trapezoidal rule) was adopted after it.
- Periodic boundary: van Keken case 1a (41 × 41, `periodic_boundary = True`) against its extrusion in y, 5 steps:
  velocity within 2-3% (particles in different positions), the velocity at x = 0 and x = Lx equal to 1e-16, vy 1e-4
  of vx.
- `T_initial = 1`, the 3D sedimentation modes, the lithology and the trajectories: a 3D rift (161 × 3 × 31) runs
  and writes them.
- The 2D outputs (magmatism, `theunissen_sedimentation`, lithology and trajectories) are the same as those of the
  previous commit within the differences between two runs of the same code (1e-13 in Phi, 1e-10 relative in the
  velocity; MUMPS).


## Restart

A run of 20 steps with checkpoints every 20 kyr, restarted from the checkpoint of step 10 after the outputs written
after it were deleted, against the run without the restart (all the zarr stores at all the output steps):

| Case | Restart | Result |
|---|---|---|
| 2D rift (121 × 41) with magmatism, extraction, `theunissen_sedimentation`, lithology and trajectories, 2 ranks | 2 ranks | the same step lines in `FD.out`; temperature, density, pressure, surface and lithology identical; Phi 2e-14, velocity 2e-20 m/s: the differences between two runs without restart (MUMPS) |
| the same | 3 ranks | Phi 3e-8, temperature 1e-3 °C: smaller than between the runs without restart with 2 and 3 ranks (Phi 5e-7, temperature 5e-3 °C) |
| 2D rift (161 × 31) with `sp_mode = fastscape` (marine), 2 ranks | 2 ranks | surface identical (FastScape restored), the rest within the differences between two runs |
| rift of `examples/svg_scenarios/rifting` of tapIOca on a refined mesh (264 × 73 nodes, 2.5 km zones, magmatism), 4 ranks | 2, 3 and 4 ranks | the same number of particles at the end; temperature 2e-3 °C, surface 4e-3 m, velocity 9e-16 m/s (with another number of ranks each rank reads all the particle files and keeps those of its elements: the migration of DMSwarm only reaches the neighbor ranks) |
| 3D van Keken (41 × 3 × 41), periodic, RK4, lithology and trajectories, 4 ranks | 4 and 2 ranks | the same differences as between two runs without restart (density 0.23 kg/m3): the 3D runs are not exactly repeatable (order of the particles after the migration) |
