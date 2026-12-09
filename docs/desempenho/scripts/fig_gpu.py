"""mandyocjll on a GPU (partial results): a) time of one Stokes solve (Uzawa) of the synthetic 3D problem on CPU in
Hypatia, GMRES + GAMG, viscosity contrast 1e4, for 10, 20 and 40 processes (data/gpu/hypatia_cpu_342318.csv, from
scripts of gpu_bench of the mandyocjll branch gpu); b) time of 20 steps of the 3D model2 on a PC with a GPU, from
docs/desempenho/gpu_model2.md (the numbers of the table of that file are the ones below).

    python fig_gpu.py DATA OUT
"""
import csv
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker

data, out = Path(sys.argv[1]), Path(sys.argv[2])
rows = list(csv.DictReader(open(data / "gpu" / "hypatia_cpu_342318.csv")))
meshes = [("S", "201 × 9 × 41 (0,22 M)"), ("M", "201 × 21 × 41 (0,52 M)"), ("301x31x61", "301 × 31 × 61 (1,7 M)"),
          ("L", "401 × 41 × 81 (4,0 M)")]
colors = ["#a0aec0", "#38a169", "#d69e2e", "#2b6cb0"]
fig, (a, b) = plt.subplots(1, 2, figsize=(12, 4.2), layout="constrained", gridspec_kw=dict(width_ratios=[1.1, 1]))
for (m, label), c in zip(meshes, colors):
    s = sorted((int(r["np"]), float(r["stokes_s"])) for r in rows if r["malha"] == m and r["contraste"] == "10000"
               and "gamg" in r["opcoes"])
    a.plot(*zip(*s), "o-", color=c, label=label)
    a.annotate(f"{s[0][1] / s[-1][1]:.1f}×".replace(".", ","), (s[-1][0], s[-1][1]), textcoords="offset points", xytext=(6, 0),
               fontsize=8, color="0.3", va="center")
a.set_xscale("log"); a.set_yscale("log"); a.set_xticks([10, 20, 40]); a.set_xticklabels(["10", "20", "40"])
a.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter()); a.set_xlim(8, 55); a.set_xlabel("processos MPI (1 nó do Hypatia)"); a.set_ylabel("tempo de um Stokes (s)")
a.set_title("a) CPU: GMRES + GAMG, contraste de viscosidade 1e4", fontsize=10, loc="left")
a.grid(color="0.9", which="both"); a.legend(frameon=False, fontsize=8, title="malha (incógnitas de velocidade)",
                                            title_fontsize=8, loc="center right", bbox_to_anchor=(1, 0.3))
versions = [("CPU, 20 ranks", 3676), ("GPU: só o solve", 765), ("+ montagem COO\ne partículas", 655),
            ("+ threshold\ndo GAMG 0,02", 590), ("+ rtol = 1e-5", 478)]
bars = b.bar(range(len(versions)), [t for _, t in versions], color=["0.55"] + ["#2b6cb0"] * 4, width=0.65)
for i, (_, t) in enumerate(versions):
    b.text(i, t + 60, f"{t} s" + ("" if i == 0 else f"\n{3676 / t:.1f}×".replace(".", ",")), ha="center", fontsize=8)
b.set_xticks(range(len(versions))); b.set_xticklabels([v for v, _ in versions], fontsize=8)
b.set_ylabel("tempo de 20 passos (s)"); b.set_ylim(0, 4300)
b.set_title("b) PC com GPU: model2 3D, 201 × 21 × 41", fontsize=10, loc="left")
b.grid(axis="y", color="0.9"); b.set_axisbelow(True)
fig.savefig(out, dpi=150)
print("ok", out)
