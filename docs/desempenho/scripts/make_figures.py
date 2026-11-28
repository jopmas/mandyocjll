"""Figures of docs/desempenho (C++ x Julia in the scenario rft_sed_melt on Hypatia): python make_figures.py

data/jll_steps.csv: step, nonlinear iterations (FD.out of mandyocjll)
data/jll_outputs.csv: step, Unix time of the write of the output (temperature.zarr chunk)
data/cpp_steps.csv: step, Stokes solves, seconds of the timed phases (Stokes and heat, FD.out of Mandyoc)
"""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parents[1]
JL, CPP, INK, GRID = "#2a78d6", "#eb6834", "#52514e", "#e4e3de"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8.5, "axes.edgecolor": GRID, "axes.labelcolor": INK,
                     "xtick.color": INK, "ytick.color": INK, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
                     "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False, "savefig.dpi": 200,
                     "savefig.bbox": "tight", "lines.linewidth": 1.8, "figure.constrained_layout.use": True})
jl = np.loadtxt(HERE / "data/jll_steps.csv", delimiter=",")
out = np.loadtxt(HERE / "data/jll_outputs.csv", delimiter=",")
cpp = np.loadtxt(HERE / "data/cpp_steps.csv", delimiter=",")
JOB_START_JL = 1795727446            # 2026-11-26T18:10:46-03:00 (sacct Start of job 336643)
C_TOTAL = 44798.0                    # seconds from the start of job 336642 to the last write of FD.out
extra = (C_TOTAL - cpp[:, 2].sum()) / len(cpp)          # seconds per step not timed in FD.out (particles, surface...)


def smooth(y, n=25):
    return np.convolve(y, np.ones(n) / n, mode="same")


fig, (a, b) = plt.subplots(1, 2, figsize=(7.4, 2.9))
a.plot(cpp[:, 0], smooth(cpp[:, 1]), color=CPP, label="Mandyoc (C++)")
a.plot(jl[:, 0], smooth(jl[:, 1]), color=JL, label="mandyocjll (Julia)")
a.set_xlabel("passo"); a.set_ylabel("soluções de Stokes por passo"); a.set_ylim(0, None)
a.set_title("iterações não lineares (média de 25 passos)", loc="left"); a.legend()
b.plot(cpp[:, 0], np.cumsum(cpp[:, 2] + extra) / 3600, color=CPP, label="Mandyoc (C++), estimado")
b.plot(out[:, 0], (out[:, 1] - JOB_START_JL) / 3600, "o-", color=JL, ms=3, label="mandyocjll (Julia)")
b.set_xlabel("passo"); b.set_ylabel("tempo desde o início (h)"); b.set_title("tempo acumulado", loc="left"); b.legend()
fig.savefig(HERE / "figures/iteracoes_tempo.png"); plt.close(fig)
print("extra seconds per C++ step:", round(extra, 2))
