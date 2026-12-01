"""Figures and numbers of the refined mesh benchmark (rift of 30 Myr, rifting_sedimentation.svg of tapIOca without
surface processes): 5 km uniform, 5 km refined to 1 km (x 400-800 km, first 150 km) and 1 km uniform.

    python fig_refinamento.py DATA OUT

DATA has refine/{coarse,refined,fine} with the zarr outputs; writes OUT/refinamento_*.png and refinamento.json.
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
from scipy.interpolate import RegularGridInterpolator

data, out = Path(sys.argv[1]), Path(sys.argv[2])
out.mkdir(parents=True, exist_ok=True)
CASES = [("coarse", "uniforme 5 km"), ("refined", "refinada 5 km → 1 km"), ("fine", "uniforme 1 km")]
LAYERS = ["astenosfera", "manto litosférico", "crosta inferior", "crosta superior", "crosta superior (topo)", "ar"]
COLORS = ["#d9a05b", "#8c6d46", "#5b7fa6", "#c9c3a3", "#e0dcc0", "#ffffff"]
AIR = 5


def read(case, name, t):
    """Field `name` at the output nearest to t Myr: (x, z, values), x and z in km."""
    g = zarr.open(data / "refine" / case / f"{name}.zarr", mode="r")
    i = int(np.argmin(np.abs(g["time"][:] - t)))
    return g["x"][:] / 1e3, g["z"][:] / 1e3, np.asarray(g[name][i], float), float(g["time"][i])


def nodes(case):
    g = zarr.open(data / "refine" / case / "temperature.zarr", mode="r")
    return g["x"][:] / 1e3, g["z"][:] / 1e3


# 1. lithology and isotherms at 0, 15 and 30 Myr
cmap, norm = ListedColormap(COLORS), BoundaryNorm(np.arange(-0.5, 6), 6)
times = [0, 15, 30]
fig, axes = plt.subplots(len(CASES), len(times), figsize=(15, 8.4), sharex=True, sharey=True, constrained_layout=True)
for r, (case, label) in enumerate(CASES):
    for c, t in enumerate(times):
        ax = axes[r, c]
        x, z, lit, tt = read(case, "lithology", t)
        ax.pcolormesh(x, z + 40, np.clip(lit, 0, AIR), cmap=cmap, norm=norm, shading="nearest", rasterized=True)
        xt, zt, T, _ = read(case, "temperature", t)
        cs = ax.contour(xt, zt + 40, T, levels=[550, 800, 1300], colors=["#2b6cb0", "#c05621", "#9b2c2c"], linewidths=0.8)
        ax.set_xlim(300, 900); ax.set_ylim(-160, 5)
        ax.set_title(f"{label}: {tt:.0f} Myr", fontsize=10)
        if c == 0: ax.set_ylabel("profundidade (km)")
        if r == len(CASES) - 1: ax.set_xlabel("x (km)")
handles = [plt.Rectangle((0, 0), 1, 1, fc=COLORS[i], ec="0.5") for i in range(AIR)]
fig.legend(handles, LAYERS[:AIR], loc="lower center", ncol=5, bbox_to_anchor=(0.5, -0.05), frameon=False)
fig.savefig(out / "refinamento_litologia.png", dpi=150, bbox_inches="tight")
plt.close(fig)

# 2. the meshes: every 4th line of the refined mesh against the uniform ones
fig, ax = plt.subplots(figsize=(10, 3.6), constrained_layout=True)
x, z = nodes("refined")
for v in x[::4]: ax.axvline(v, color="0.3", lw=0.3)
for v in z[::4]: ax.axhline(v + 40, color="0.3", lw=0.3)
ax.axvspan(400, 800, color="#5b7fa6", alpha=0.15); ax.axhspan(-110, 40, color="#5b7fa6", alpha=0.10)
ax.set_xlim(0, 1200); ax.set_ylim(-360, 40); ax.set_xlabel("x (km)"); ax.set_ylabel("profundidade (km)")
ax.set_title(f"malha refinada: {len(x)} × {len(z)} nós (uma linha a cada 4); zonas de 1 km sombreadas")
fig.savefig(out / "refinamento_malha.png", dpi=150)
plt.close(fig)

# 3. differences to the fine mesh: temperature and log10 strain rate on the fine nodes of the refined zone, and the
# lithology on the fine lithology grid, at every output time
xf, zf = nodes("fine")
zone = (xf >= 400) & (xf <= 800), (zf + 40 >= -110)
g_f = {n: zarr.open(data / "refine" / "fine" / f"{n}.zarr", mode="r") for n in ("temperature", "strain_rate", "lithology")}
res = {}
for case, _ in CASES[:2]:
    g = {n: zarr.open(data / "refine" / case / f"{n}.zarr", mode="r") for n in ("temperature", "strain_rate", "lithology")}
    rows = []
    for tf_i, tt in enumerate(g_f["temperature"]["time"][:]):
        i = int(np.argmin(np.abs(g["temperature"]["time"][:] - tt)))
        if abs(g["temperature"]["time"][i] - tt) > 0.01: continue
        xc, zc = g["temperature"]["x"][:] / 1e3, g["temperature"]["z"][:] / 1e3
        Z, X = np.meshgrid(zf[zone[1]], xf[zone[0]], indexing="ij")
        def on_fine(field):
            return RegularGridInterpolator((zc, xc), field, bounds_error=False, fill_value=None)((Z, X))
        Tf = np.asarray(g_f["temperature"]["temperature"][tf_i])[np.ix_(zone[1], zone[0])]
        Tc = on_fine(np.asarray(g["temperature"]["temperature"][i], float))
        ef = np.log10(np.maximum(np.asarray(g_f["strain_rate"]["strain_rate"][tf_i])[np.ix_(zone[1], zone[0])], 1e-22))
        ec = on_fine(np.log10(np.maximum(np.asarray(g["strain_rate"]["strain_rate"][i], float), 1e-22)))
        # lithology: nearest cell of the case on the fine lithology grid, inside the zone, without the air
        lf_x, lf_z = g_f["lithology"]["x"][:] / 1e3, g_f["lithology"]["z"][:] / 1e3
        lc_x, lc_z = g["lithology"]["x"][:] / 1e3, g["lithology"]["z"][:] / 1e3
        ix = (lf_x >= 400) & (lf_x <= 800); iz = lf_z + 40 >= -110
        Lf = np.asarray(g_f["lithology"]["lithology"][tf_i])[np.ix_(iz, ix)]
        jx = np.clip(np.searchsorted(lc_x, lf_x[ix]), 1, len(lc_x) - 1); jx -= (lf_x[ix] - lc_x[jx - 1]) < (lc_x[jx] - lf_x[ix])
        jz = np.clip(np.searchsorted(lc_z, lf_z[iz]), 1, len(lc_z) - 1); jz -= (lf_z[iz] - lc_z[jz - 1]) < (lc_z[jz] - lf_z[iz])
        Lc = np.asarray(g["lithology"]["lithology"][i])[np.ix_(jz, jx)]
        rock = (Lf != AIR) | (Lc != AIR)
        rows.append(dict(t=float(tt), T_rel_L2=float(np.linalg.norm(Tc - Tf) / np.linalg.norm(Tf)),
                         T_max=float(np.abs(Tc - Tf).max()), logedot_mean_abs=float(np.abs(ec - ef).mean()),
                         lithology_mismatch=float((Lc != Lf)[rock].mean())))
    res[case] = rows
fig, axes = plt.subplots(1, 3, figsize=(14, 3.6), constrained_layout=True)
for case, label in CASES[:2]:
    t = [r["t"] for r in res[case]]
    axes[0].plot(t, [r["T_max"] for r in res[case]], label=label)
    axes[1].plot(t, [r["logedot_mean_abs"] for r in res[case]], label=label)
    axes[2].plot(t, [100 * r["lithology_mismatch"] for r in res[case]], label=label)
axes[0].set_ylabel("|ΔT| máximo (°C)"); axes[1].set_ylabel("média de |Δ log10 ε̇|"); axes[2].set_ylabel("litologia diferente (%)")
for ax in axes: ax.set_xlabel("tempo (Myr)"); ax.grid(alpha=0.3)
axes[0].legend(frameon=False)
fig.suptitle("diferença para a malha uniforme de 1 km, na zona refinada (x 400–800 km, até 110 km de profundidade)")
fig.savefig(out / "refinamento_diferencas.png", dpi=150)
plt.close(fig)
json.dump(res, open(out / "refinamento.json", "w"), indent=1)
for case, _ in CASES[:2]:
    r = res[case][-1]
    print(case, f"30 Myr: T max {r['T_max']:.1f} C, rel L2 {r['T_rel_L2']:.2e}, |dlog edot| {r['logedot_mean_abs']:.3f}, "
          f"lithology mismatch {100 * r['lithology_mismatch']:.2f}%")
