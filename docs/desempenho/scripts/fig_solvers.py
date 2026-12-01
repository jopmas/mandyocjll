"""Figure of the Stokes solvers in 3D (test 8 v2: model2 in SI units, 5 steps, 40 MPI ranks on Hypatia).

    python fig_solvers.py OUT

Wall times (s) from v2/timing.txt of /scratch/jpmacedo/mandyocjll_tests (jobs 337516 to 337518, 01/12/2026).
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

out = Path(sys.argv[1])
meshes = ["S\n201 × 9 × 41", "M\n201 × 21 × 41", "L\n401 × 41 × 81"]
times = {                                      # None: did not finish (memory or convergence)
    "Julia MUMPS": [579, 5989, None],
    "Julia GMRES + GAMG": [221, 1265, 9938],
    "Julia GMRES + bjacobi": [1425, 8002, None],
    "C++ MUMPS": [757, 6545, None],
    "C++ iterativo (GMRES + bjacobi)": [2074, 10605, None],
}
colors = ["#2a78d6", "#1b9e77", "#7aa6e0", "#eb6834", "#f2a37f"]
fig, ax = plt.subplots(figsize=(10, 4), constrained_layout=True)
w = 0.16
for k, ((name, t), c) in enumerate(zip(times.items(), colors)):
    pos = np.arange(3) + (k - 2) * w
    vals = [v if v is not None else 0 for v in t]
    ax.bar(pos, vals, w, color=c, label=name)
    for p, v in zip(pos, t):
        if v is None and not (name.startswith("C++") and p > 1.5):
            ax.text(p, 300, "×", ha="center", color=c, fontsize=12, fontweight="bold")
ax.set_xticks(np.arange(3)); ax.set_xticklabels(meshes); ax.set_yscale("log"); ax.set_ylim(100, 3e4)
ax.set_ylabel("tempo de 5 passos (s)"); ax.grid(axis="y", alpha=0.3); ax.legend(frameon=False, fontsize=8, ncol=2)
ax.set_title("model2 3D em SI, 40 processos (× = não terminou)")
fig.savefig(out / "solvers_3d.png", dpi=150)
