# mandyocjll documentation

mandyocjll is a port of [Mandyoc](https://github.com/ggciag/mandyoc) (C++/PETSc) to Julia. It reads the same input
files (`param.txt`, `interfaces.txt`, `input_*_0.txt`), runs the same 2D and 3D thermomechanical model (particles in cell,
Q1-P0 Stokes with Uzawa, nonlinear viscoplastic rheology, heat equation) and writes the outputs in zarr, with the
names and units of the NetCDF files of [tapIOca](https://github.com/jopmas/tapioca).

| Page | Contents |
|---|---|
| [tutorial.md](tutorial.md) | from a scenario to the figures: inputs with tapIOca or Python, running, reading the outputs |
| [apostila/apostila_mandyocjll.pdf](apostila/apostila_mandyocjll.pdf) | handbook (in Portuguese): the model, the code, a tutorial and the validation, with figures |
| [installation.md](installation.md) | Julia, PETSc, MPI, `make` and the compiled image |
| [running.md](running.md) | the `mandyocjll` command, its options, MPI, tapIOca run scripts |
| [parameters.md](parameters.md) | what is read from `param.txt` and `interfaces.txt`, and what is not ported yet |
| [outputs.md](outputs.md) | the zarr stores, reading them in Python, conversion to NetCDF |
| [numerics.md](numerics.md) | the numerical methods and where mandyocjll differs from the C++ code |
| [validation.md](validation.md) | tests and comparisons with the C++ code |
| [development.md](development.md) | layout of the code, names, tests, rebuilding the image |
| [branches.md](branches.md) | the branch of each feature |
| [bugs_mandyoc_cpp/bugs_mandyoc_cpp.pdf](bugs_mandyoc_cpp/bugs_mandyoc_cpp.pdf) | bugs found in the C++ code during the port (in Portuguese) |
| [desempenho/desempenho_cpp_julia.pdf](desempenho/desempenho_cpp_julia.pdf) | performance of mandyocjll and of the C++ code on Hypatia (in Portuguese), with the scripts and data |
| [desempenho/gpu_model2.md](desempenho/gpu_model2.md) | the 3D model2 rift on one GPU against 20 CPU ranks (in Portuguese) |
| [relatorio_zarr/comparacao_zarr_ascii.pdf](relatorio_zarr/comparacao_zarr_ascii.pdf) | zarr and ASCII outputs compared: size and writing time (in Portuguese), with the scripts and data |
| [rename_table.csv](rename_table.csv) | old Mandyoc names and the names used in mandyocjll |

The examples of Mandyoc are in [`../examples`](../examples), and the same examples drawn as SVG scenarios of tapIOca
are in [`../examples/examples_svg`](../examples/examples_svg).

Every PDF lives under `docs/`, in the folder of its source and of the script that builds it. The PDFs are not in git
(`*.pdf` in `.gitignore`, so that a pull never conflicts on them): build them on each machine, with xelatex for the
first four and Python with matplotlib for the last:

```bash
python3 docs/apostila/build_apostila.py                       # apostila/apostila_mandyocjll.pdf
(cd docs/apostila && xelatex apostila_julia.tex && xelatex apostila_julia.tex)   # apostila/apostila_julia.pdf
python3 docs/bugs_mandyoc_cpp/build_pdf.py                    # bugs_mandyoc_cpp/bugs_mandyoc_cpp.pdf
python3 docs/desempenho/scripts/build_pdf.py                  # desempenho/desempenho_cpp_julia.pdf
python3 docs/desempenho/scripts/build_pdf.py docs/desempenho/desempenho_cpp_julia_v2.md   # desempenho_cpp_julia_v2.tex and .pdf
(cd docs/desempenho && xelatex desempenho_cpp_julia_v2.tex && xelatex desempenho_cpp_julia_v2.tex)   # the same PDF from the .tex
python3 docs/relatorio_zarr/scripts/make_report.py docs/relatorio_zarr   # relatorio_zarr/comparacao_zarr_ascii.pdf
```

Quick start:

```bash
cd ~/opt/mandyocjll
make                                          # once: dependencies and compiled image (a few minutes)
cd examples/vanKeken1997_case1a
bash run.sh 4                                 # inputs (Python) and a run with 4 MPI ranks
python ../plot_example.py .
```
