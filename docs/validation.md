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
julia --project=. test/mpirun.jl 3 test_volume_balance.jl
julia --project=. test/mpirun.jl 4 test_magmatism.jl
julia --project=. test/test_options.jl
julia -t 4 --project=. test/test_checkpoint.jl
julia test/test_random_draw.jl
julia --project=. test/test_runge_kutta_4.jl
julia --project=. test/test_metamorphism.jl
julia --project=. test/mock/build.jl cudss /tmp/mock.so && julia --project=. test/test_cudss.jl /tmp/mock.so     # Linux, PETSc of conda
julia --project=. test/test_cudss.jl                                                                       # on a GPU
julia --project=. test/mock/build.jl particles /tmp/mock.so && julia --project=. test/test_gpu_particles.jl /tmp/mock.so
julia --project=. test/test_gpu_particles.jl                                                               # on a GPU
julia --project=. test/test_rheology.jl <mandyoc>/src <petsc>/include
julia --project=. test/mpirun.jl 1 van_keken.jl 81 6 300
```

Each test prints `RESULT OK` or `RESULT FAIL`:

| Test | What it checks | Result |
|---|---|---|
| `test_particle_swarm.jl` (default of `mpirun.jl`) | migration of 243,000 particles between ranks, closed and periodic, with the shim and the native location | same particles and positions with 1, 2, 4 and 6 ranks |
| `test_thermal.jl` | transient diffusion (order 2), two layers and radiogenic heating (steady state), advection-diffusion, periodic | errors 1e-10 or analytical order |
| `test_stokes.jl` | two-layer Couette flow, closed and periodic; effective weight of the FSSA | 1e-14; FSSA as intended and as in C++ |
| `test_stokes.jl`, `test_stokes3d.jl` (Winkler) | column at rest with the open base; uniform basal displacement h (pressure shifted by -drho g h, no flow); h = A cos(2 pi x/L) (3D: times cos(2 pi y/Ly)); each closed and periodic in x | p0 = rho g L to 1e-12; velocity 3e-10 (3D: 9e-10) of the scale; pressure 1e-9; w opposite to h and \|w dt/h\| < 1; 2D on 1-2 ranks, 3D on 1, 2 and 4 |
| `test_open_boundary.jl` | particles leaving at an open boundary | exact count, positions 1e-10 m |
| `test_gpu_particles.jl` | update, move and sums on the mesh by the kernels of `csrc/particles.cu` against those of Julia: every `rheology_model`, Euler and RK4, periodic, ring, refined, healing, shear heating, reactions, magmatism, 2D and 3D | on an RTX 4050, 29 cases: 2e-15, 3e-9 with magmatism (single precision); the same with the stand-in on the CPU |
| `test_particle_control.jl` | particles per element and layers after adding and removing | within the limits, same hash for any number of ranks |
| `test_refined_mesh.jl` | refined meshes: transient diffusion and the free-slip mode on meshes stretched in x and z (spacing varying by 3), two-layer heat conduction and Couette flow on a mesh with a refined zone (interface at a node), particles on a mesh refined in x and z | order 2 (errors 2.29, 0.571, 0.143 and 0.0171, 0.00427, 0.00107); 2e-11 and 2e-14 (exact at the nodes); all particles in their element and rank, with 1 and 4 ranks |
| `test_random_draw.jl` | pseudorandom numbers of the particles against fixed values; distribution and correlation of 10^6 numbers (no PETSc) | same values in any system and version of Julia |
| `test_options.jl` | options of `param.txt` and rows of `interfaces.txt` that are unknown; the list of `src/options.jl` against the options read in `src/` (no PETSc) | the same names; only the unknown ones in the warning |
| `test_checkpoint.jl` | arrays compressed by several threads, read back with zlib; arrays of the checkpoints with the zarr and the NetCDF outputs | the same bytes |
| `test_volume_balance.jl` | net flux of the prescribed velocity in a closed box (2D, 3D, periodic, annulus) and in an open one; Uzawa with the inflow 0.1% too small | flux exact to 1e-12; the iterations stop, and the velocity is within 1e-3 of the balanced one, on 1 and 3 ranks |
| `test_magmatism.jl` | position of the extracted melt in 2D and 3D: above the shallowest particle that melted since the last extraction, also when nothing melts in the last updates; no extraction without new melt | the position of that particle and the peak of the surface within one surface point, the same with 1 and 4 ranks |
| `test_surface.jl` | surface moved by a prescribed velocity (uniform horizontal, vertical varying in x and y) in 2D and 3D, against the exact height; steady river profile of FastScape with uniform uplift, in the 2D strip and on a 3D grid, against the exact discrete profile | surface within 30 m of an uplift of 3 km (interpolation in space), the same in 2D and 3D and with 1, 2 and 4 ranks; river profile 5e-15 |
| `test_runge_kutta_4.jl` | one RK4 step of a rigid rotation whose angular velocity grows linearly in time, in 2D and 3D (no PETSc) | error order 5.04 for one step (global order 4); Euler 2.00 |
| `test_stokes3d.jl` (assembly) | 3D matrix by COO against `MatSetValuesLocal` with Winkler foundation, FSSA and variable viscosity, closed and periodic | velocity within 1e-12 (relative) |
| `test_matrix_free.jl` (CUDA), `test_matrix_free_default.jl` | matrix-free product of the 3D velocity matrix against the assembled one; when it is the default and when the matrix is stored | 5e-16; the choice of each case |
| `test_cudss.jl` | direct solver on the GPU against MUMPS, with an arbitrary right-hand side: closed, no slip, periodic, Winkler, refined, annulus, 3D; LU when the matrix is not symmetric or not positive definite. Without a GPU, the same code with CHOLMOD and UMFPACK in the place of cuDSS (`test/mock`) | backward error below 1e-16, also on an RTX 4050 |
| `test_rheology.jl` | viscosity of the 13 rheologies against the C++ function (compiled from the Mandyoc source) | 1e-14 |
| `test_metamorphism.jl` | density of the line of eclogite and of a density table against the exact values; reader and its error messages (serial) | exact to rounding |
| `van_keken.jl` | van Keken et al. (1997), case 1a | vrms peak 0.003103 (C++: 0.003111) |

## Features on the GPU

`python test/gpu_features.py OUT` runs a small rift (201 x 76 nodes, 4 steps) with one feature at a time on the CPU and on the GPU and
compares the last output: RK4, `variable_bcv`, `multi_velocity`, Winkler, eclogite, surface processes, magmatism with extraction,
refined mesh (also with 2 ranks), strain healing, `basal_heat`, rheologies 0 and 19, NetCDF and restart (with zarr and with NetCDF outputs). With `--gpu-options ""` it
compares 1 rank with several on the CPU, without a GPU: all pass, with velocities within 1e-5 (relative L2 norm), and the restarted run is identical.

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
- 2D periodic models (and the full annulus) store the velocity matrix without the zeros of the stencil of width 2. Against
  the version that stored them, on the CPU: annulus 769 x 129, 5 steps on one process, GMRES + GAMG 60 s and 217 iterations
  instead of 82 s and 296; MUMPS 45 s and 2.1 GB instead of 57 s and 2.8 GB. Velocity within 1e-6 with GMRES (its
  tolerance) and 3e-13 with MUMPS. The 3D matrix, made by COO, never had these zeros.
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
| 2D Winkler foundation (101 × 61, crustal root), checkpoint at 100 kyr, 2 ranks | 2 ranks | relief over the root identical at all the output steps (h and p0 are in the checkpoint) |

## Winkler foundation (`winkler_foundation`)

Compensation of a crustal root (box of 1000 × 150 km with 30 km of air, crust of 35 km at 2800 kg/m3 with a root of
+30 km and 400 km wide, mantle at 3300 kg/m3, 101 × 61 nodes, 1 Myr, 2 ranks), against the C++ code of the branch
`winkler` of `jopmas/mandyoc_jpm` with the same `param.txt`. Relief = mean height of the surface over the root minus
far from it; Airy gives 4.545 km.

| Case | mandyocjll: peak, at 1 Myr | C++: peak, at 1 Myr |
|---|---|---|
| fixed base | 3.858, 3.578 km | 3.855, 3.599 km |
| Winkler, `winkler_delta_rho = 10` | 4.858, 3.850 km | 4.857, 3.855 km |
| the same with `dt_max` 4 times larger | 4.921, 3.839 km | 4.920, 3.861 km |
| open base, `winkler_delta_rho = 0` | 4.873, 3.874 km | 4.871, 3.878 km |
| full density in the spring (3300) | 3.699, 3.545 km | 3.699, 3.553 km |

p0 is 3.7238e9 Pa in both codes. With the base open the root reaches the Airy relief in about 40 kyr; with the base
fixed it reaches 85% of it in 350 kyr.

The same case (0.3 Myr) with `periodic_boundary = True`: relief within 0.9 m of the closed box (C++: 6.7 m), peak
4.858 km (C++: 4.855 km). With `nondimensionalization = True` mandyocjll gives the same outputs (it solves in SI
units); the C++ code gives the same h as the dimensional run (6e-6) until `dt_max` acts, which it ignores in
nondimensional runs (bug 27). In 3D (51 × 3 × 31, the 2D section extruded in y, 0.1 Myr), against the 2D run on the
same mesh, basal displacement h (min/mean/max of each step):

| | 3D against 2D | against the C++ code |
|---|---|---|
| mandyocjll | 3.5e-3 (identical at the first step) | 2D: 3.8e-3 |
| C++ | 1.3e-2 with FSSA; without FSSA identical at the first steps and 6e-4 later | |

The C++ 3D run differs from its 2D run because its 3D FSSA has no effect (bug 29); p0 is 3.7223e9 Pa in the four runs.
