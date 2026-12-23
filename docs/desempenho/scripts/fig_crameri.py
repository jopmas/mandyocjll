"""Figure crameri_soerguimento.png of docs/desempenho: Crameri et al. (2012), case 2, run by the C++ code with the
corrected FSSA (branch winkler of mandyoc_jpm, commit 548dcf6), against the reference codes.

    python fig_crameri.py

data/crameri/uplift.json is examples/Crameri2012_case2/run_new_fssa/uplift.json of that branch (written by its
uplift.py): the highest point of the tracked surface minus its initial height, at each output, and the curves of the
reference codes digitized from the paper. (a) the uplift; (b) the C++ code minus each reference, interpolated on the
times of the run.
"""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parents[1]
d = json.load(open(HERE / "data/crameri/uplift.json"))
run = next(iter(d["runs"].values()))
t, u = np.array(run["t_myr"]), np.array(run["uplift_m"])
names = {"I2VES": "I2VES", "STAGYY": "StagYY", "UNDERWORLD": "Underworld"}
colors = {"I2VES": "#4c72b0", "STAGYY": "#55a868", "UNDERWORLD": "#8172b2"}

fig, ax = plt.subplots(1, 2, figsize=(12, 4))
for k, r in d["reference"].items():
    tr, ur = np.array(r["t_myr"]), np.array(r["uplift_m"])
    ax[0].plot(tr, ur, color=colors[k], lw=1.2, label=names[k])
    sel = (t >= tr.min()) & (t <= tr.max())
    ax[1].plot(t[sel], u[sel] - np.interp(t[sel], tr, ur), color=colors[k], lw=1.2,
               label=f"C++ − {names[k]}")
ax[0].plot(t, u, color="#c8102e", lw=2, label="mandyoc (C++), FSSA corrigido")
ax[0].set_ylabel("soerguimento central máximo (m)")
ax[0].set_xlim(0, 21); ax[0].set_ylim(0, None); ax[0].legend(fontsize=8, loc="lower right")
ax[0].set_title("(a) soerguimento sobre a pluma", fontsize=10)
ax[1].axhline(0, color="0.6", lw=0.8)
ax[1].set_ylabel("diferença (m)"); ax[1].set_xlim(0, 21); ax[1].legend(fontsize=8)
ax[1].set_title("(b) C++ menos cada referência", fontsize=10)
for a in ax:
    a.set_xlabel("tempo (milhões de anos)"); a.grid(color="0.92")
fig.tight_layout()
fig.savefig(HERE / "figures/crameri_soerguimento.png", dpi=150)
