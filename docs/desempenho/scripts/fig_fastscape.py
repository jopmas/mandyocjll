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

sys.path.insert(0, str(Path(__file__).resolve().parent))
import estilo as es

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

# cross-section at the middle of y at 30 Myr: lithology shaded by the strain, isotherms, sediments (layer 6); the layers
# of model2 (rheologies from A of interfaces.txt), the weak seed (layer 2) in the lithospheric mantle
layers3 = [(0, 0, "asthenosphere", "wet_olivine", 1.0, 3378.0), (1, 1, "lithospheric_mantle", "dry_olivine", 1.0, 3354.0),
           (2, 2, "weak_seed", "dry_olivine", 0.1, 3354.0), (3, 3, "lithospheric_mantle", "dry_olivine", 1.0, 3354.0),
           (4, 4, "lower_crust", "wet_quartz", 1.0, 2800.0), (5, 5, "upper_crust", "wet_quartz", 1.0, 2700.0),
           (6, 6, "sediments", "wet_quartz", 1.0, 2400.0), (7, 7, "air", "air", 1.0, 1.0)]
colors3 = es.colors_of(layers3)
fig, axes = plt.subplots(2, 1, figsize=(12, 7.2), sharex=True, layout="constrained")
for k, (ax, case) in enumerate(zip(axes, ("none", "fastscape"))):
    g = {n: z_open(f"fs3d/{case}", n) for n in ("lithology", "strain", "temperature")}
    i = nearest(g["lithology"], 30)
    def section(n):
        j = g[n]["y"].shape[0] // 2
        return g[n]["x"][:], g[n]["z"][:], np.asarray(g[n][n][i][:, j, :]), g[n]["y"][j]
    x, z, lit, y = section("lithology")
    es.plot_lithology(ax, (x, z, lit, colors3), section("strain")[:3], section("temperature")[:3],
                      label_x=[620, 700, 880] if k == 0 else None)
    ax.set_ylim(-160, 5); ax.set_xlim(500, 1100); ax.set_ylabel("Depth [km]")
    ax.set_title(f"{'tectonics only' if case == 'none' else 'FastScape'}: y = {y / 1e3:.0f} km, "
                 f"Time = {g['lithology']['time'][i]:.2f} Myr", loc="left", fontsize=10)
    if case == "fastscape":
        sed = (lit == 6).sum(axis=0) * abs(float(z[1] - z[0]))
        res["3d_sediment_max_km"] = float(sed.max() / 1e3)
axes[1].set_xlabel("Distance [km]")
es.strain_bar(axes[0], position=(0.02, 0.08))
es.layers_legend(fig, es.layer_handles(layers3))
fig.savefig(out / "fastscape_3d_secao.png", dpi=150, bbox_inches="tight")
plt.close(fig)

# ---- 2D ----------------------------------------------------------------------------------------------------------
# only the runs that reached 30 Myr (the first FastScape run blew up at 10 Myr, see the text)
cases2 = [c for c in ("none", "theunissen", "fastscape") if (data / "fs2d" / c / "surface.zarr").exists()
          and z_open(f"fs2d/{c}", "surface")["time"][:].max() > 29.5]
labels2 = {"none": "no surface processes", "theunissen": "theunissen_sedimentation", "fastscape": "FastScape"}
fig, axes = plt.subplots(len(cases2), 1, figsize=(12, 3.3 * len(cases2) + 1.2), sharex=True, layout="constrained",
                         squeeze=False)
legend_layers = []
for k, (ax, case) in enumerate(zip(axes[:, 0], cases2)):
    # layers of the run (infos_*.txt): without surface processes the air is layer 5, with them the sediments deposited
    # by Mandyoc are the layers 5 to 34 (one per Myr, alternating SEDIMENT_COLORS) and the air is 35
    layers = es.layers_from_infos(next((data / "fs2d" / case).glob("infos_*.txt")))
    legend_layers = max(legend_layers, layers, key=len)
    g = {n: z_open(f"fs2d/{case}", n) for n in ("lithology", "strain", "temperature")}
    i = int(np.argmax(g["lithology"]["time"][:])) if case == "fastscape" else nearest(g["lithology"], 30)
    field = lambda n: (g[n]["x"][:], g[n]["z"][:], np.asarray(g[n][n][i]))
    es.plot_lithology(ax, (*field("lithology")[:2], np.asarray(g["lithology"]["lithology"][i]).astype(int), es.colors_of(layers)),
                      field("strain"), field("temperature"), label_x=[420, 480, 570] if k == 0 else None)
    ax.set_xlim(350, 850); ax.set_ylim(-110, 5); ax.set_ylabel("Depth [km]")
    ax.set_title(f"{labels2[case]}: Time = {g['lithology']['time'][i]:.2f} Myr", loc="left", fontsize=10)
axes[-1, 0].set_xlabel("Distance [km]")
es.strain_bar(axes[0, 0], position=(0.98, 0.08), loc="lower right")
es.layers_legend(fig, es.layer_handles(legend_layers))
fig.savefig(out / "fastscape_2d_litologia.png", dpi=150, bbox_inches="tight")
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
