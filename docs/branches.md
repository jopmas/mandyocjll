# Branches

`main` has all the features together and is the branch to run. Each feature also keeps its own branch, which is not
deleted after the merge. A branch holds the code as it was when the feature was finished, so it also has everything
that `main` had before that commit, and not what came later.

| Branch | Feature | Last commit |
|---|---|---|
| `feat/surface-processes` | surface tracking and surface processes in 2D (`sp_mode`) | 31a1588 |
| `feat/magmatism` | melting, extraction and extrusion in 2D and 3D | 6babebe |
| `feat/basal-heat-multi-velocity` | `basal_heat`, `multi_velocity` and the first `nondimensionalization` | 9277328 |
| `feat/nondimensionalization` | the same with `denok` converted in 3D | 495e168 |
| `feat/model-3d` | 3D model | 301ea00 |
| `feat/rk4` | RK4 with velocity varying in time, 2D and 3D | b629724 |
| `feat/fastscape` | FastScape (`sp_mode = fastscape`) and the surface in 3D | 6f4df9b |
| `feat/restart` | checkpoints and restart; the restart with another number of ranks came later (85c8817) | 6c2ba93 |
| `feat/refined-mesh` | refined meshes (`mesh_from_ascii`) | a1550fd |
| `gpu-solver-options`, `gpu/fora-do-solver`, `gpu/montagem-gpu` | 3D on a GPU: velocity solver; COO assembly and threaded particles; assembly in CUDA | 64bbe09, 4509493, fd53d44 |
| `spherical_shell` | annulus (`geometry = annulus`) | c3183f9 |
| `winkler` | Winkler foundation, without the GPU code | 966a332 |
| `netcdf_output` | NetCDF-4 outputs, on top of the annulus | a07d3fc |
| `feat/anel-winkler-netcdf-gpu` | the three above together with the GPU code | merged in `main` by the pull request 4 |
| `gpu/matriz-k-livre` | velocity matrix applied on the GPU without storing it (`-matrix_free`; first 3D with 1 rank, then also 2D, periodic, annulus and several ranks), pressure gradient matrix without zeros | d068a1b, 886a0b1 |
| `gpu/k-livre-padrao` | the matrix-free product as the default in 3D on the GPU (`-no_matrix_free` turns it off); the default in 2D came later, in `gpu/matriz-k-livre` | on top of `gpu/matriz-k-livre` |
| `perf/k-periodica-sem-zeros` | 2D velocity matrix of periodic models (and of the full annulus) without the zeros of the wide stencil, on the CPU too | on top of `main` 9b2e7d9 |
| `metamorphism` | metamorphic reactions of the layers in 2D (`rho_eclogite`, `density_table`), without the GPU code | d6417be |
| `feat/unknown-options` | warning about unknown options in `param.txt` and `interfaces.txt` | on top of `main` d7acb71 |
| `fix/volume-balance` | boundary velocity that does not conserve volume: corrected in `tools/refined_mesh.py`, warned at the start of a run, and the Uzawa iterations stop when they diverge | on top of `main` 0d0a76d |
| `fix/particle-draw-2d` | particles added in 2D drawn with a hash, as in 3D, instead of `rand_r`, which differs between macOS and Linux | on top of `main` 74e50d1 |
| `fix/magma-position` | melt extracted above the shallowest particle that melted since the last extraction, instead of x = 0 when nothing melted in the last particle update; the position is also saved in the checkpoints | on top of `main` 5103ca4 |
| `feat/fixed-particle-draw` | own function for the pseudorandom numbers of the particles (initial positions, added particles, `random_initial_strain`) instead of `hash` of Julia, which changed in Julia 1.13: every model starts from other particles than before | on top of `main` 5103ca4 |
| `perf/particulas-2d` | 2D particle loops with the Julia threads, as in 3D, and particle control with sorted elements instead of a dictionary; the same results, bit by bit with one thread | on top of `main` 372f996 |
| `gpu/cudss-2d` | direct solver of the 2D velocity on the GPU with cuDSS (`csrc/cudss_solver.cu`) | on top of `main` b84f9c0 |
| `gpu/particulas` | update, move and sums on the mesh of the particles in CUDA, 2D and 3D (`csrc/particles.cu`, `src/gpu_particles.jl`; `-particles_cpu` keeps them in Julia) | on top of `gpu/cudss-2d` and `perf/particulas-2d` |
| `faster_velocity_solve`, `perf/direct-solver-one-solve` | direct solver with one substitution per velocity solve instead of the three of GMRES, checked once per Stokes problem; the first is on top of `metamorphism` (9cd7bda, b4b10f2, 054c5c0, not in `main`), the second has only this change, with cuDSS and the matrix-free product too | 582e885; on top of `main` 1d22a00 |
| `perf/checkpoint-paralelo` | checkpoints and outputs compressed by all the threads of the rank, in the same format; writing them no longer discards the particles on the GPU; checkpoints with `netcdf_output = True` had no arrays and could not be restarted | on top of `main` 1d22a00 |

- The commit 6babebe also has `periodic_boundary` in 3D and the 3D sedimentation modes: they were made together with
  the 3D magmatism.
- `netcdf_output` alone crashes in MUMPS with more than one rank on Linux when HDF5_jll is used. `main` has the fix
  (4704494).
- A new feature starts from `main` in its own branch and goes back with `git merge --no-ff`, and the branch stays. To
  change a feature that is already in `main`, bring its branch up to date with `main` first, work there and merge again.
