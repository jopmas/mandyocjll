# Development

## Layout

| Path | |
|---|---|
| `src/Mandyocjll.jl` | the module |
| `src/parameters.jl` | `ModelParameters` and `LayerProperties` (all the settings of a run) |
| `src/reader.jl` | `param.txt`, `interfaces.txt` and the ASCII fields |
| `src/particle_swarm.jl` | 2D DMDAs, DMSwarm, particle location (shim or native) and advection |
| `src/random_draw.jl` | pseudorandom numbers of the particles (own function: do not change it, or every model starts from other particles) |
| `src/particle_control.jl` | adding and removing particles (2D) |
| `src/thermal.jl`, `src/thermal3d.jl` | heat equation in 2D and 3D (the 3D file also has the 3D DMDAs) |
| `src/stokes.jl`, `src/stokes3d.jl` | Stokes (Q1-P0, FSSA) in 2D and 3D; the Uzawa iterations (`uzawa!`) are shared |
| `src/rheology.jl` | viscosity, plasticity, strain, particles to mesh, pressure, nonlinear loop, viscosity ramp, the `Model` |
| `src/metamorphism.jl` | density of the layers as a function of T and P (`rho_eclogite`, `density_table`), 2D |
| `src/rheology3d.jl` | the same in 3D: particles, particles to mesh, pressure, addition and removal, `Model3D` |
| `src/surface.jl` | surface tracking and surface processes (2D and 3D) |
| `src/fastscape.jl` | coupling with FastScapeLib (`sp_mode = fastscape`): calls of its Fortran API, on rank 0 |
| `src/magmatism.jl` | melt extraction and extrusion (the melting is in `src/rheology.jl`) |
| `src/checkpoint.jl` | checkpoints (`snapshot_interval`) and restart (`-restart`) |
| `src/output.jl` | zarr writer |
| `src/main.jl` | `run_scenario`: reads a scenario and runs it |
| `bin/mandyocjll` | command line, MPI launch, compiled image |
| `bin/image.jl`, `build/` | compiled image (PackageCompiler) |
| `csrc/` | C shim that fills `cell_dm->ops` for the DMSwarm location (option `shim`) |
| `tools/zarr2nc.py`, `tools/use_petsc.jl` | zarr to NetCDF; choice of PETSc and MPI |
| `src/options.jl` | names of the options of `param.txt` and `interfaces.txt`, for the warning about the unknown ones: add each new option there |
| `tools/refined_mesh.py` | nodes of a refined mesh from zones, and a uniform scenario interpolated on them |
| `docs/apostila/` | handbook (Portuguese): LaTeX source `apostila_mandyocjll.tex` (built by `build_apostila.py`) and Markdown version `apostila_mandyocjll.md`, `scripts/make_figures.py` the figures |
| `test/` | tests and comparisons with the C++ code |
| `examples/` | examples of Mandyoc, also as SVG scenarios |

## Conventions

- Names follow `docs/rename_table.csv`: each variable or function that comes from Mandyoc has a descriptive name and
  the old one in a comment (`particle_swarm # dms`).
- Comments and printed messages are in English.
- An option of `param.txt` that changes the result and has not been ported must stop the run (`check_unsupported`
  in `src/main.jl`), never be ignored.
- A bug of the C++ code is fixed here, documented in `docs/bugs_mandyoc_cpp/bugs_mandyoc_cpp.md` (with a suggested fix for the C++
  code) and, when useful, reproducible with an option (`fssa_legacy`, `cpp_order`). Rebuild the PDF with
  `python3 docs/bugs_mandyoc_cpp/build_pdf.py` (needs xelatex).

## After a change

1. Run the tests of [validation.md](validation.md) that cover the change.
2. Run an example (`examples/*/run.sh`) with 1 and 4 ranks; the results must not depend on the number of ranks.
3. `make image`, or `mandyocjll` will run without the image (with a warning).

PETSc is called through the low-level `LibPETSc` interface of PETSc.jl 0.5.6. Two pitfalls found: `MatStencil` is in
the wrong order in that version (use `MatSetValuesLocal`), and `DMLOCATEPOINT_POINT_NOT_FOUND` is -367.

`test/bench_stokes.jl` measures the time of each stage of a Stokes solve.

## Compiled image and rounding

A run with the compiled image (`bin/mandyocjll.dylib` or `.so`) and the same run without it (Julia compiles the
code at run time, e.g. when the image is out of date) give results that differ by rounding: in a 2D rift with
`sp_mode = diffusion` the first step took 30 nonlinear iterations with the image and 28 without it, and after that
the runs drift apart slowly (0.7 m in the surface after 30 steps), as any two runs whose rounding differs. Each mode
is deterministic: two runs with the image are identical, and so are two runs without it. The image is built with
the default of PackageCompiler (`cpu_target = native`, no extra optimization flags), so the difference comes from the
code generated for the image (different inlining and compilation of the same functions), not from a different
CPU target; it has not been traced to one function.

In practice:

- compare two versions of the code in the same mode: both with an up-to-date image, or both without it (move
  `bin/mandyocjll.stamp` away, or change a file of `src/` without running `make image`);
- a run that printed `the compiled image is out of date` was made without the image;
- both modes are equally valid.

Runs with magmatism also differ between two runs in the same mode, by about 1e-13 in Phi and 1e-10 (relative) in
the velocity (MUMPS); see [validation.md](validation.md).
