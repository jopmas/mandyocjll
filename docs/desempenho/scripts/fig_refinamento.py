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
from scipy.interpolate import RegularGridInterpolator

sys.path.insert(0, str(Path(__file__).resolve().parent))
import estilo as es

data, out = Path(sys.argv[1]), Path(sys.argv[2])
out.mkdir(parents=True, exist_ok=True)
CASES = [("coarse", "uniform 5 km"), ("refined", "refined 5 km → 1 km"), ("fine", "uniform 1 km")]
AIR = 5


def read(case, name, t):
    """Field `name` at the output nearest to t Myr: (x, z, values), x and z in km."""
    g = zarr.open(data / "refine" / case / f"{name}.zarr", mode="r")
    i = int(np.argmin(np.abs(g["time"][:] - t)))
    return g["x"][:] / 1e3, g["z"][:] / 1e3, np.asarray(g[name][i], float), float(g["time"][i])


def nodes(case):
    g = zarr.open(data / "refine" / case / "temperature.zarr", mode="r")
    return g["x"][:] / 1e3, g["z"][:] / 1e3


# 1. lithology shaded by the strain, with the isotherms of 550, 800 and 1300 C, at 0, 15 and 30 Myr (style of the
# videos of post_processing, estilo.py)
layers = es.layers_from_infos(next((data / "refine" / "coarse").glob("infos_*.txt")))
colors = es.colors_of(layers)
times = [0, 15, 30]
fig, axes = plt.subplots(len(CASES), len(times), figsize=(15, 9.6), sharex=True, sharey=True, layout="constrained")
for r, (case, label) in enumerate(CASES):
    for c, t in enumerate(times):
        ax = axes[r, c]
        x, z, lit, tt = read(case, "lithology", t)
        xs, zs, e, _ = read(case, "strain", t)
        xt, zt, T, _ = read(case, "temperature", t)
        es.plot_lithology(ax, (x * 1e3, z * 1e3, lit, colors), (xs * 1e3, zs * 1e3, e), (xt * 1e3, zt * 1e3, T),
                          label_x=[420, 600, 780] if (r == 0 and c == 0) else None)
        ax.set_xlim(300, 900); ax.set_ylim(-160, 5)
        ax.set_title(f"{label}: Time = {tt:.2f} Myr", fontsize=10, loc="left")
        if c == 0: ax.set_ylabel("Depth [km]")
        if r == len(CASES) - 1: ax.set_xlabel("Distance [km]")
es.strain_bar(axes[0, 0], position=(0.97, 0.11), loc="lower right")
es.layers_legend(fig, es.layer_handles(layers))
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

# 3. differences to the fine mesh at each output time of the fine mesh, in the refined zone (x 400-800 km, from the
# top of the domain to 110 km below the initial surface): temperature and log10 strain rate on the fine nodes that are
# not air in both meshes, and the lithology on the fine lithology grid. The meshes write their outputs at
# slightly different times (every 50 steps, and dt depends on the mesh), so the temperature and the strain rate of the
# case are interpolated linearly in time between its two outputs around the time of the fine mesh, and the lithology is
# taken from the nearest output.
xf, zf = nodes("fine")
zone = (xf >= 400) & (xf <= 800), (zf + 40 >= -110)
g_f = {n: zarr.open(data / "refine" / "fine" / f"{n}.zarr", mode="r") for n in ("temperature", "strain_rate", "lithology")}
res = {}
for case, _ in CASES[:2]:
    g = {n: zarr.open(data / "refine" / case / f"{n}.zarr", mode="r") for n in ("temperature", "strain_rate", "lithology")}
    tc = g["temperature"]["time"][:]
    xc, zc = g["temperature"]["x"][:] / 1e3, g["temperature"]["z"][:] / 1e3
    Z, X = np.meshgrid(zf[zone[1]], xf[zone[0]], indexing="ij")
    def on_fine(field):
        return RegularGridInterpolator((zc, xc), field, bounds_error=False, fill_value=None)((Z, X))
    def at(name, tt, transform=lambda f: f):
        k = int(np.clip(np.searchsorted(tc, tt) - 1, 0, len(tc) - 2)); w = (tt - tc[k]) / (tc[k + 1] - tc[k])
        return on_fine((1 - w) * transform(np.asarray(g[name][name][k], float)) + w * transform(np.asarray(g[name][name][k + 1], float)))
    log_edot = lambda f: np.log10(np.maximum(f, 1e-22))
    rows = []
    for tf_i, tt in enumerate(g_f["temperature"]["time"][:]):
        if tt > tc[-1]: continue
        Tf = np.asarray(g_f["temperature"]["temperature"][tf_i])[np.ix_(zone[1], zone[0])]
        Tc = at("temperature", tt)
        ef = log_edot(np.asarray(g_f["strain_rate"]["strain_rate"][tf_i])[np.ix_(zone[1], zone[0])])
        ec = at("strain_rate", tt, log_edot)
        # lithology: nearest output in time, nearest cell of the case on the fine lithology grid, without the air
        i = int(np.argmin(np.abs(tc - tt)))
        lf_x, lf_z = g_f["lithology"]["x"][:] / 1e3, g_f["lithology"]["z"][:] / 1e3
        lc_x, lc_z = g["lithology"]["x"][:] / 1e3, g["lithology"]["z"][:] / 1e3
        ix = (lf_x >= 400) & (lf_x <= 800); iz = lf_z + 40 >= -110
        Lf = np.asarray(g_f["lithology"]["lithology"][tf_i])[np.ix_(iz, ix)]
        jx = np.clip(np.searchsorted(lc_x, lf_x[ix]), 1, len(lc_x) - 1); jx -= (lf_x[ix] - lc_x[jx - 1]) < (lc_x[jx] - lf_x[ix])
        jz = np.clip(np.searchsorted(lc_z, lf_z[iz]), 1, len(lc_z) - 1); jz -= (lf_z[iz] - lc_z[jz - 1]) < (lc_z[jz] - lf_z[iz])
        Lc = np.asarray(g["lithology"]["lithology"][i])[np.ix_(jz, jx)]
        rock = (Lf != AIR) | (Lc != AIR)
        # without the nodes that are air in both meshes (T = 0 in both), which would lower the means
        solid = (Tf > 0) | (Tc > 0)
        dT = (Tc - Tf)[solid]
        rows.append(dict(t=float(tt), T_rel_L2=float(np.linalg.norm(dT) / np.linalg.norm(Tf[solid])),
                         T_max=float(np.abs(dT).max()), T_mean=float(np.abs(dT).mean()),
                         logedot_mean_abs=float(np.abs(ec - ef)[solid].mean()), lithology_mismatch=float((Lc != Lf)[rock].mean())))
    res[case] = rows
fig, axes = plt.subplots(1, 3, figsize=(14, 3.9), constrained_layout=True)
for (case, _), label, color in zip(CASES[:2], ("uniforme 5 km", "refinada 5 → 1 km"), ("#c05621", "#2b6cb0")):
    t = [r["t"] for r in res[case]]
    axes[0].plot(t, [r["T_max"] for r in res[case]], color=color, label=f"{label}: máximo")
    axes[0].plot(t, [r["T_mean"] for r in res[case]], color=color, ls="--", label=f"{label}: média")
    axes[1].plot(t, [r["logedot_mean_abs"] for r in res[case]], color=color, label=label)
    axes[2].plot(t, [100 * r["lithology_mismatch"] for r in res[case]], color=color, label=label)
axes[0].set_ylabel("|ΔT| (°C)"); axes[1].set_ylabel("média de |Δ log10 ε̇|"); axes[2].set_ylabel("células com outra litologia (%)")
axes[0].set_title("a) temperatura", loc="left"); axes[1].set_title("b) taxa de deformação", loc="left")
axes[2].set_title("c) litologia", loc="left")
for ax in axes: ax.set_xlabel("tempo (Myr)"); ax.grid(alpha=0.3); ax.set_xlim(0, 30)
axes[0].legend(frameon=False, fontsize=8); axes[1].legend(frameon=False, fontsize=8)
fig.suptitle("Diferença em relação à malha uniforme de 1 km, na zona refinada (x de 400 a 800 km, até 110 km de profundidade)")
fig.savefig(out / "refinamento_diferencas.png", dpi=150)
plt.close(fig)
json.dump(res, open(out / "refinamento.json", "w"), indent=1)
for case, _ in CASES[:2]:
    r = res[case][-1]
    print(case, f"{r['t']:.2f} Myr: T max {r['T_max']:.1f} C, mean {r['T_mean']:.1f} C, rel L2 {r['T_rel_L2']:.2e}, |dlog edot| {r['logedot_mean_abs']:.3f}, "
          f"lithology mismatch {100 * r['lithology_mismatch']:.2f}%")
