"""Figures of the FastScape benchmarks (rifts of 30 Myr).

    python fig_fastscape.py DATA OUT

DATA has fs3d/{none,fastscape} (model2 in SI units: 201 x 9 x 41 nodes, sediment layer 6, air 7) and
fs2d/{none,theunissen,fastscape} (rifting_sedimentation.svg of tapIOca, 2 km: sediments in the layers 5 to 34, air 35);
writes OUT/fastscape_*.png and fastscape.json (heights of the surface and thickness of the sediments).
"""
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import zarr
from matplotlib.colors import ListedColormap, BoundaryNorm

data, out = Path(sys.argv[1]), Path(sys.argv[2])
out.mkdir(parents=True, exist_ok=True)
res = {}


def z_open(case, name):
    return zarr.open(data / case / f"{name}.zarr", mode="r")


def nearest(g, t):
    return int(np.argmin(np.abs(g["time"][:] - t)))


# ---- 3D ----------------------------------------------------------------------------------------------------------
TOP = 40e3                       # air layer: the initial surface is at z = -40 km
times = [5, 10, 20, 30]
fig, axes = plt.subplots(2, len(times), figsize=(16, 5.2), sharex=True, sharey=True, constrained_layout=True)
for r, case in enumerate(("none", "fastscape")):
    g = z_open(f"fs3d/{case}", "surface")
    x, y = g["x"][:] / 1e3, g["y"][:] / 1e3
    for c, t in enumerate(times):
        i = nearest(g, t)
        h = (np.asarray(g["surface"][i]) + TOP) / 1e3
        im = axes[r, c].pcolormesh(x, y, h, cmap="gist_earth", vmin=-3, vmax=2, shading="nearest")
        axes[r, c].set_title(f"{'só tectônica' if case == 'none' else 'FastScape'}: {g['time'][i]:.0f} Myr", fontsize=10)
        axes[r, c].set_xlim(500, 1100)
        if r == 1: axes[r, c].set_xlabel("x (km)")
    axes[r, 0].set_ylabel("y (km)")
fig.colorbar(im, ax=axes, label="altitude (km)", shrink=0.8)
fig.savefig(out / "fastscape_3d_mapas.png", dpi=150)
plt.close(fig)

fig, ax = plt.subplots(1, 2, figsize=(14, 4), constrained_layout=True)
for case, color in (("none", "0.4"), ("fastscape", "#2b6cb0")):
    g = z_open(f"fs3d/{case}", "surface")
    x = g["x"][:] / 1e3
    for t, ls in zip((10, 20, 30), (":", "--", "-")):
        i = nearest(g, t)
        h = (np.asarray(g["surface"][i]).mean(axis=0) + TOP) / 1e3
        ax[0].plot(x, h, color=color, ls=ls, label=f"{'só tectônica' if case == 'none' else 'FastScape'}, {g['time'][i]:.0f} Myr")
    t_all = g["time"][:]
    relief = [(np.asarray(g["surface"][k]).max() - np.asarray(g["surface"][k]).min()) / 1e3 for k in range(len(t_all))]
    ax[1].plot(t_all, relief, color=color, label="só tectônica" if case == "none" else "FastScape")
    res[f"3d_{case}_relief_km"] = float(relief[-1])
ax[0].set_xlim(400, 1200); ax[0].set_xlabel("x (km)"); ax[0].set_ylabel("altitude média em y (km)"); ax[0].legend(frameon=False, fontsize=8)
ax[1].set_xlabel("tempo (Myr)"); ax[1].set_ylabel("relevo: máximo − mínimo (km)"); ax[1].legend(frameon=False)
for a in ax: a.grid(alpha=0.3)
fig.savefig(out / "fastscape_3d_perfis.png", dpi=150)
plt.close(fig)

# cross-section at the middle of y: lithology at 30 Myr, with the sediments (layer 6)
colors = ["#d9a05b", "#8c6d46", "#8c6d46", "#8c6d46", "#5b7fa6", "#c9c3a3", "#f2d22e", "#ffffff"]
names = ["astenosfera", "manto litosférico", "", "", "crosta inferior", "crosta superior", "sedimentos (FastScape)", "ar"]
fig, axes = plt.subplots(2, 1, figsize=(12, 6), sharex=True, constrained_layout=True)
for ax, case in zip(axes, ("none", "fastscape")):
    g = z_open(f"fs3d/{case}", "lithology")
    i = nearest(g, 30); j = g["y"].shape[0] // 2
    lit = np.asarray(g["lithology"][i][:, j, :])
    ax.pcolormesh(g["x"][:] / 1e3, (g["z"][:] + TOP) / 1e3, lit, cmap=ListedColormap(colors), norm=BoundaryNorm(np.arange(-0.5, 8), 8),
                  shading="nearest", rasterized=True)
    ax.set_ylim(-60, 5); ax.set_xlim(500, 1100); ax.set_ylabel("profundidade (km)")
    ax.set_title(f"{'só tectônica' if case == 'none' else 'FastScape'}: litologia em y = {g['y'][j] / 1e3:.0f} km, {g['time'][i]:.0f} Myr")
    if case == "fastscape":
        sed = (lit == 6).sum(axis=0) * abs(float(g["z"][1] - g["z"][0]))
        res["3d_sediment_max_km"] = float(sed.max() / 1e3)
axes[1].set_xlabel("x (km)")
handles = [plt.Rectangle((0, 0), 1, 1, fc=colors[k], ec="0.5") for k in (0, 1, 4, 5, 6)]
fig.legend(handles, [names[k] for k in (0, 1, 4, 5, 6)], loc="lower center", ncol=5, bbox_to_anchor=(0.5, -0.06), frameon=False)
fig.savefig(out / "fastscape_3d_secao.png", dpi=150, bbox_inches="tight")
plt.close(fig)

# ---- 2D ----------------------------------------------------------------------------------------------------------
# only the runs that reached 30 Myr (the first FastScape run blew up at 10 Myr, see the text)
cases2 = [c for c in ("none", "theunissen", "fastscape") if (data / "fs2d" / c / "surface.zarr").exists()
          and z_open(f"fs2d/{c}", "surface")["time"][:].max() > 29.5]
labels2 = {"none": "sem processos", "theunissen": "theunissen_sedimentation", "fastscape": "FastScape"}
fig, axes = plt.subplots(len(cases2), 1, figsize=(12, 2.8 * len(cases2)), sharex=True, constrained_layout=True)
sed_colors = ["#d9a05b", "#8c6d46", "#5b7fa6", "#c9c3a3", "#e0dcc0"] + [plt.cm.YlOrBr(0.3 + 0.6 * k / 29) for k in range(30)] + ["#ffffff"]
for ax, case in zip(np.atleast_1d(axes), cases2):
    g = z_open(f"fs2d/{case}", "lithology")
    i = int(np.argmax(g["time"][:])) if case == "fastscape" else nearest(g, 30)
    lit = np.asarray(g["lithology"][i]).astype(int)
    # layers of the run (C line of interfaces.txt): without surface processes there are no sediment layers and the
    # air is layer 5; the air is mapped to 35, the last color
    air = len(open(data / "fs2d" / case / "interfaces.txt").readline().split()) - 2
    lit[lit == air] = 35
    ax.pcolormesh(g["x"][:] / 1e3, (g["z"][:] + TOP) / 1e3, lit, cmap=ListedColormap(sed_colors),
                  norm=BoundaryNorm(np.arange(-0.5, 36), 36), shading="nearest", rasterized=True)
    ax.set_xlim(350, 850); ax.set_ylim(-45, 4); ax.set_ylabel("profundidade (km)")
    ax.set_title(f"{labels2[case]}: {g['time'][i]:.0f} Myr (sedimentos em amarelo/marrom, um tom por Myr)")
np.atleast_1d(axes)[-1].set_xlabel("x (km)")
fig.savefig(out / "fastscape_2d_litologia.png", dpi=150)
plt.close(fig)

fig, ax = plt.subplots(figsize=(12, 3.6), constrained_layout=True)
for case, color in zip(cases2, ("0.4", "#c05621", "#2b6cb0")):
    g = z_open(f"fs2d/{case}", "surface")
    i = int(np.argmax(g["time"][:])) if case == "fastscape" else nearest(g, 30)
    ax.plot(g["x"][:] / 1e3, (np.asarray(g["surface"][i]) + TOP) / 1e3, color=color, label=f"{labels2[case]}, {g['time'][i]:.0f} Myr")
ax.set_xlim(300, 900); ax.set_xlabel("x (km)"); ax.set_ylabel("altitude (km)"); ax.grid(alpha=0.3); ax.legend(frameon=False)
fig.savefig(out / "fastscape_2d_superficie.png", dpi=150)
plt.close(fig)
json.dump(res, open(out / "fastscape.json", "w"), indent=1)
print(res)
