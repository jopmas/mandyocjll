# Running a scenario

`bin/mandyocjll` is the executable. Run it in the folder of the scenario, as the C++ `mandyoc`:

```bash
~/opt/mandyocjll/bin/mandyocjll -n 4 -seed 0,5,8 -strain_seed 0.0,1.0,1.0
julia ~/opt/mandyocjll/bin/mandyocjll -n 4 -seed 0,5,8 -strain_seed 0.0,1.0,1.0
mpiexec -n 4 ~/opt/mandyocjll/bin/mandyocjll -seed 0,5,8 -strain_seed 0.0,1.0,1.0
```

The three forms are equivalent. With `-n`, mandyocjll starts the ranks itself with the `mpiexec` of the MPI it uses;
with `mpiexec`, it must be the `mpiexec` of that MPI (`LocalPreferences.toml`), and mandyocjll stops with a message if
it is not. To call it as `mandyocjll`, link it into a folder of the `PATH`:

```bash
ln -s ~/opt/mandyocjll/bin/mandyocjll ~/.local/bin/
```

## Options

| Option | |
|---|---|
| `-n RANKS` | number of MPI ranks (default: 1); not with `mpiexec` |
| `-i FOLDER` | folder of the scenario (default: current folder) |
| `-o FOLDER` | folder of the outputs (default: folder of the scenario); `param.txt` is copied to it |
| `-seed L1,L2,...` | layers (0 = bottom layer) with initial strain |
| `-strain_seed S1,S2,...` | initial strain of these layers (default: 0.5 for each) |
| `-h_air H` | thickness of the air layer [m], needed by the depth dependent rheology (`viscosity_dependence = depth`) |
| `-restart C` | continue from the checkpoint `C`: a `checkpoint_<step>` folder (in the output folder, or a path), or `last`, the latest one in the output folder |
| `-uzawa_monitor` | prints the residual of each Uzawa iteration (rank 0), and the iterations and time of each Uzawa call |
| `-Px N`, `-Py N`, `-Pz N` | number of ranks in x, y (3D) and z (default: chosen by PETSc) |
| `-h`, `--help` | help |

Any other option goes to PETSc (e.g. `-log_view`, `-veloc_ksp_view`). With `solver = direct` the velocity is solved with
one substitution per Uzawa iteration (`-veloc_ksp_type gmres` restores the three of GMRES, with the same solution).
`-strain_seed_constant`, accepted by the C++ code where it has no effect, is ignored. A layer with `weakening_seed` in
`interfaces.txt` uses that value instead of `-strain_seed`. A layer of `-seed` that does not exist stops the run (the
C++ code writes out of the array, see the bugs document).

## On a GPU

With a PETSc built with CUDA, the velocity and temperature solves run on one GPU through PETSc options, and so do the particles
(`csrc/particles.cu`). The assembly of the 2D matrices and of the temperature stays on the CPU, where it is a small part of a step:

```bash
JULIA_NUM_THREADS=16 mandyocjll -seed 0,2 -strain_seed 0.0,1.0 \
  -mat_type aijcusparse -dm_vec_type cuda -use_gpu_aware_mpi 0 \
  -veloc_ksp_type gmres -veloc_pc_type gamg -veloc_pc_gamg_threshold 0.02
```

- Use 1 rank: several ranks sharing one GPU make the solve several times slower.
- The particles are updated, moved and summed on the mesh by the GPU, in 2D and 3D, with every `rheology_model`, RK4, magmatism and
  metamorphic reactions. They come back to the memory of the host only for the particle control, the surface and the outputs. In 3D they
  need about 80 bytes of the GPU each; if they do not fit, the run warns and does them on the CPU. `-particles_cpu` always does.
- `JULIA_NUM_THREADS` (or `julia -t`) sets the threads of the particles (2D and 3D; the update is serial with magmatism) and of the 3D assembly.
  `bin/mandyocjll` sets `UCX_ERROR_SIGNALS` so that the UCX of MPI does not catch the signal the Julia GC uses to stop
  the threads.
- When the matrix is stored on the GPU (below), the matrix products of the GAMG setup (the Galerkin product is repeated
  at every assembly) run there. The
  `cusparseSpGEMMreuse` that PETSc uses keeps buffers that grow with all the intermediate products: 8.5 GB kept and a
  16 GB peak for 0.5 million velocity unknowns. `-mat_cusparse_spgemm_lowmem` comes from the PETSc patch
  `tools/petsc_spgemm_lowmem.patch` (PETSc 3.24): `cusparseSpGEMM` with `CUSPARSE_SPGEMM_ALG3`, by chunks of
  `-mat_cusparse_spgemm_chunk_fraction` (0.2) of the products, keeping no buffers (peak 7.4 GB, setup 2 times slower
  than with the reuse buffers, 5 times faster than on the CPU). Apply it in `PETSC_DIR` with `git apply` and run
  `make` again. Without the patch, PETSc warns that the option was not used; add
  `-matptap_backend_cpu -matmatmult_backend_cpu -mattransposematmult_backend_cpu -mat_product_algorithm_backend_cpu`
  to keep the products on the CPU (3.7 GB) instead of the 16 GB peak.
- `-veloc_pc_gamg_threshold 0.02` reduced the GMRES iterations in the 3D rifts of tapIOca; 0.05, a larger GMRES
  restart, other Chebyshev degrees and the rigid body modes as near null space were slower.
- When `make` finds `nvcc` and the PETSc has CUDA, it also builds `csrc/libmandyoc_gpu.so`. Then, with
  `-dm_vec_type cuda`, the values of the element blocks of the 3D velocity matrix are made on the GPU and go to
  `MatSetValuesCOO` without leaving it. `-assembly_cpu` makes them on the CPU, as without the library.
  After an update that changes a `csrc/*.cu`, run `make` again: with an older library the run stops with an
  error about `mandyoc_gpu_coo_values3_spring`. The spring of `winkler_foundation` is included in these values.
- By default the GPU does not store the velocity matrix (2D or 3D): it stays in the host memory, only for the GAMG setup, and the
  GPU applies it from the element matrices (`csrc/matrix_free.cu`). It is the same operator (`test/test_matrix_free.jl`).
  mandyocjll then also sets the options that keep the matrix products of the GAMG on the CPU, or PETSc would copy the
  matrix to the GPU: `-matptap_backend_cpu -matmatmult_backend_cpu -mattransposematmult_backend_cpu
  -mat_product_algorithm_backend_cpu -veloc_pc_gamg_square_N_mat_product_algorithm_backend_cpu` (N from 0 to
  3). With `-log_view`, PETSc may list some of them as options "that were not used": it is harmless. On a 6 GB RTX 4050,
  model2 with 201 x 21 x 41 nodes and 20 steps took 1040 s and 1.0 GB, against 1730 s and 5.8 GB with the matrix on the
  GPU and about 5400 s with 10 CPU ranks (i5-13450HX), and a synthetic Stokes solve with 401 x 41 x 81 nodes fit in 4.4 GB (and 7.7 GB of host memory).
- With `solver = direct` (the default of `param.txt`), 2D and one rank, the velocity is solved on the GPU with NVIDIA cuDSS when `make`
  found it ([installation.md](installation.md#cudss)): no `-veloc_*` option is needed, only `-mat_type aijcusparse -dm_vec_type cuda`. The
  rows of the fixed nodes and of the periodic copies are eliminated first and the rest is factored by Cholesky (LU if it is not
  positive definite; `-veloc_mat_mandyoc_cudss_cholesky 0` always uses LU). Without cuDSS, with more ranks or in 3D it is MUMPS, on the
  CPU; `-veloc_pc_factor_mat_solver_type mandyoc_cudss` or `mumps` chooses, also in 3D while the factors fit in the memory of the GPU.
  `-thermal_pc_type lu -thermal_pc_factor_mat_solver_type mandyoc_cudss` does the same for the temperature. The run prints
  `velocity: direct solver on the GPU (cuDSS)`. RTX 4050 and i5-13450HX, plate of 401 x 148 nodes in an annulus, 20 steps:
  12 s with the particles on the GPU too, 19 s with `-particles_cpu` (10 threads), 40 s with MUMPS on 10 CPU ranks (PETSc with its
  reference BLAS, not an optimized one). cuDSS and the particles use 0.5 GB of the GPU there. In 3D only the small case of
  `test/test_cudss.jl` was solved on a GPU.
- This works in a box or in the annulus, with several ranks, `periodic_boundary` and refined meshes. The matrix is still
  stored on the GPU with `-veloc_pc_type` other than `gamg` (as MUMPS; not cuDSS), `-mat_type` other than `aijcusparse`,
  `-assembly_cpu`, `-assembly_setvalues` or a `libmandyoc_gpu.so` older than this kernel. The run prints which of the two it uses, and why. `-no_matrix_free` stores
  the matrix, for comparisons or to use `-mat_cusparse_spgemm_lowmem`; `-matrix_free` stops the run where the matrix-free
  product can not be used, instead of storing the matrix.
- `-assembly_setvalues` assembles the 3D velocity matrix element by element with `MatSetValuesLocal`, as before the
  COO assembly (for comparisons).
- The gain comes from the velocity solve. With a loose `denok` the Uzawa loop barely iterates and the GPU is only
  about 2.3 times faster than 20 CPU ranks in model2 (the GAMG setup is then a third of the time).
- In 2D the GPU pays off in large meshes. Add `-thermal_pc_type jacobi`: the default preconditioner of the temperature is
  slow on the GPU. `annulus_mantle_convection` on a 6 GB RTX 4050, against 10 CPU ranks (i5-13450HX, GAMG), without the
  start of the program:

  | Mesh, steps | Matrix not stored | Matrix on the GPU | 10 CPU ranks |
  |---|---|---|---|
  | 385 x 65, 20 | 7.0 s, 0.15 GB | 9.0 s, 0.2 GB | 8.5 s |
  | 1537 x 257, 10 | 38 s, 1.2 GB | 58 s, 2.1 GB | 47 s |
  | 3073 x 513, 5 | 86 s, 4.1 GB | 182 s, 5.9 GB | 290 s |

  A continental rift with 1601 x 301 nodes gained much less: about 1.25 times per nonlinear iteration, measured with the
  matrix on the GPU, and it stopped at the limit of nonlinear iterations. Compare a new 2D rift with a CPU run first.

Times and checks for the model2 rift: `docs/desempenho/gpu_model2.md`.

## What is printed

```
mandyocjll: 4 MPI rank(s), mesh 401 x 76, 36 particles per element
step 0: 8 nonlinear iterations, 7.1 s
step 1: t = 1e+04 yr, dt = 1e+04 yr, 9 nonlinear iterations, 1080000 particles (+0 -0)
velocity multiplied by -1.0 (20.0 Myr)
...
done: 478.3 s, 0.90 s of them writing the outputs (4 times)
```

For each step: the time at its end, the time step, the nonlinear iterations of Stokes, the number of particles and
those added and removed by the particle control. Warnings are printed when Uzawa or the nonlinear iterations stop
before the tolerance. Errors (missing files, options not ported, an output folder that already has zarr outputs) stop
all the ranks with a message and exit code 1. The message is printed by every rank that fails: the other ranks wait
2 s before printing and aborting, so an error of all the ranks is printed once (by rank 0), and an error of some
ranks only is printed with their number (`rank 3: ...`) instead of being lost in the abort.

## Stopping conditions and outputs

The run stops at `step_max` or when the next step would pass `time_max`. Outputs are written at step 0 and every
`step_print` steps (every `initial_print_step` steps while the time is below `initial_print_max_time`). mandyocjll
refuses to write to a folder that already has its zarr outputs: move or delete them first (except with `-restart`).

## Checkpoints and restart

With `snapshot_interval = T` (years) in `param.txt`, a checkpoint is written at the end of the first step after
each multiple of T, to the folder `checkpoint_<step>` in the output folder; the last `snapshot_files` (default 2)
are kept. To continue a run that stopped (the time limit of SLURM, a failure of the node):

```bash
mandyocjll -n 40 -seed 0,2 -strain_seed 0.0,1.0 -restart last      # same options as the first run
```

The run continues at the step after the checkpoint and appends to the zarr outputs (the outputs written after the
checkpoint are written again). The inputs must be the same (the mesh is checked); `time_max`, `step_max`,
`step_print` and `snapshot_interval` may be changed in `param.txt` before the restart. The number of ranks may be
different: the meshes are saved in natural order and the particles are redistributed among the ranks.

A checkpoint has the vectors of the meshes, all the particles (each rank writes its own, zlib compressed), the
surface and the state of FastScape, the times of the outputs already written and the state of the time loop
(`checkpoint.txt`): about 40 bytes per particle, e.g. 0.7 GB for 17 million particles. With the same number of
ranks, the restarted run is the same as the run without the restart, within the differences between two runs of the
same scenario (see [validation.md](validation.md)).

The threads of each rank (`JULIA_NUM_THREADS`) compress the arrays together. In a run with 1 rank on the GPU, use the
number of cores of the computer: that rank compresses all the particles.

## With tapIOca

`tapioca-svg` writes the run scripts of a scenario drawn in an SVG. With `code = mandyocjll` in the `setup` shape (or
`--code mandyocjll`), `run_linux.sh`, `run_mac.sh` and `run_hypatia.sh` call mandyocjll:

```bash
tapioca-svg scenario.svg -o scenario --code mandyocjll --ncores 8 --mandyoc-options="-seed 0,2 -strain_seed 0.0,1.0"
cd scenario
bash run_mac.sh            # or run_linux.sh; on Hypatia: sbatch run_hypatia.sh
```

The script runs `$MANDYOCJLL -n <ncores>` (default `$HOME/opt/mandyocjll/bin/mandyocjll`), stops if the run fails and
then creates the `.nc` files with `tools/zarr2nc.py`, the snapshots and the video (scripts of post_processing) and
the zip of the scenario. tapioca-svg warns when the scenario uses options that mandyocjll does not have yet. This
needs the branch `feat/svg-scenario-inputs` of tapIOca. On Hypatia, mandyocjll must be installed and built (`make`)
on the cluster; that script has not been tested there yet.

## Running the examples

See [`../examples/README.md`](../examples/README.md) and [`../examples/examples_svg/README.md`](../examples/examples_svg/README.md).
