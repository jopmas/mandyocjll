"""Compara as rodadas de run_benchmarks.sh (solver direto x multigrid Metal) entre si e com as referências:

- van Keken et al. (1997), caso 1a: v_rms nas unidades do artigo (velocidade em drho g h^2 / eta = 1e-7 m/s, tempo em
  eta / (drho g h) = 1e12 s, como no docs/desempenho) e o primeiro pico do artigo (0,003091 em t = 208,99);
- Crameri et al. (2012), caso 2: soerguimento máximo da superfície (ponto mais alto menos a altura inicial) contra as
  curvas digitalizadas do I2VES, do StagYY e do Underworld (examples/Crameri2012_case2/*.txt).

    python compara_benchmarks.py PASTA_DAS_RODADAS [figura.png]
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import xarray as xr

runs = Path(sys.argv[1])
fig_path = Path(sys.argv[2]) if len(sys.argv) > 2 else Path(__file__).parent / "benchmarks_metal.png"
EX = Path(__file__).resolve().parents[1] / "examples" / "Crameri2012_case2"
MYR = 3.15576e13


def trapz_weights(n):
    w = np.ones(n); w[0] = w[-1] = 0.5
    return w / w.sum()


def vrms(folder):
    v = xr.open_zarr(folder / "velocity.zarr")
    comps = [c for c in ("vx", "vy", "vz") if c in v]
    w = 1.0
    for dim in v.vx.dims[1:]:
        shape = [1] * (v.vx.ndim - 1); shape[v.vx.dims[1:].index(dim)] = v.sizes[dim]
        w = w * trapz_weights(v.sizes[dim]).reshape(shape)
    out = [float(np.sqrt((sum(np.asarray(v[c].isel(time=i).values, float) ** 2 for c in comps) * w).sum()))
           for i in range(v.sizes["time"])]
    return np.asarray(v.time.values, float) * MYR / 1e12, np.array(out) / 1e-7


def uplift(folder):
    s = xr.open_zarr(folder / "surface.zarr")
    z = np.asarray(s.surface.values, float)
    return np.asarray(s.time.values, float), z.max(axis=1) - z[0].max()


fig, ax = plt.subplots(1, 3, figsize=(15, 4))
print("## van Keken et al. (1997), caso 1a\n")
vk = {}
for name, lab, c, ls in (("vk_direto", "direto (MUMPS)", "#c8102e", "-"), ("vk_metal", "multigrid Metal", "#4c72b0", "--")):
    if (runs / name / "velocity.zarr").exists():
        t, w = vrms(runs / name); vk[name] = (t, w)
        ax[0].plot(t, w, color=c, ls=ls, label=lab)
if vk:
    ax[0].plot([208.99], [0.003091], "k*", ms=8, label="van Keken et al. (1997)")
    print("| rodada | último t | 1º pico do v_rms | t do pico |")
    print("|---|---:|---:|---:|")
    for name, (t, w) in vk.items():
        first = t < 500
        i = int(np.argmax(np.where(first, w, -1)))
        print(f"| {name} | {t[-1]:.0f} | {w[i]:.6f} | {t[i]:.1f} |")
    print("| van Keken et al. (1997) | | 0.003091 | 208.99 |")
    if len(vk) == 2:
        (t1, w1), (t2, w2) = vk["vk_direto"], vk["vk_metal"]
        n = min(len(t1), len(t2))
        d = np.abs(w2[:n] - w1[:n]) / np.abs(w1[:n]).max()
        print(f"\nMetal - direto: máx. |dv_rms| / máx. v_rms = {d.max():.1e} (nas {n} saídas comuns); "
              f"até t = 500: {d[t1[:n] < 500].max():.1e}")
ax[0].set_xlabel("tempo (adimensional)"); ax[0].set_ylabel("$v_{rms}$ (adimensional)"); ax[0].legend(fontsize=8)
ax[0].set_title("(a) van Keken 1a", fontsize=10)

print("\n## Crameri et al. (2012), caso 2\n")
refs = {k: np.loadtxt(EX / f"{k}.txt", delimiter=",") for k in ("I2VES", "STAGYY", "UNDERWORLD")}
colors = {"I2VES": "0.3", "STAGYY": "0.55", "UNDERWORLD": "0.75"}
for k, r in refs.items():
    ax[1].plot(r[:, 0], r[:, 1], color=colors[k], lw=1.2, label=k)
cr = {}
# rodada direta do mandyocjll no Hypatia (campanha v3 do docs/desempenho), se o clone de trabalho estiver ao lado
campos = Path.home() / "opt/mandyocjll/docs/desempenho/data/v3/campos.json"
if campos.exists():
    import json
    h = json.load(open(campos))["uplift"].get("crameri/jll")
    if h:
        cr["hypatia_direto"] = (np.array(h["t_myr"]), np.array(h["uplift_m"]))
        ax[1].plot(*cr["hypatia_direto"], color="#dd8452", lw=1.2, ls=":", label="direto, Hypatia (v3)")
for name, lab, c, ls in (("crameri_direto", "direto (MUMPS)", "#c8102e", "-"), ("crameri_metal", "multigrid Metal", "#4c72b0", "--")):
    if (runs / name / "surface.zarr").exists():
        t, u = uplift(runs / name); cr[name] = (t, u)
        ax[1].plot(t, u, color=c, ls=ls, lw=1.5, label=lab)
if cr:
    print("| rodada | último t (Myr) | soerguimento final (m) | " + " | ".join(f"dif. média p/ {k} (m)" for k in refs) + " |")
    print("|---|---:|---:|" + "---:|" * len(refs))
    for name, (t, u) in cr.items():
        diffs = []
        for k, r in refs.items():
            sel = (t >= r[:, 0].min()) & (t <= r[:, 0].max())
            diffs.append(np.mean(np.abs(u[sel] - np.interp(t[sel], r[:, 0], r[:, 1]))))
        print(f"| {name} | {t[-1]:.1f} | {u[-1]:.1f} | " + " | ".join(f"{x:.1f}" for x in diffs) + " |")
    base = "crameri_direto" if "crameri_direto" in cr else "hypatia_direto"
    if base in cr and "crameri_metal" in cr:
        (t1, u1), (t2, u2) = cr[base], cr["crameri_metal"]
        u1 = np.interp(t2, t1, u1); t1 = t2; n = int(np.sum(t2 <= cr[base][0].max()))
        d = u2[:n] - u1[:n]
        print(f"(referência da diferença: {base})")
        print(f"\nMetal - direto: máx. |d soerguimento| = {np.abs(d).max():.2f} m, médio {np.abs(d).mean():.2f} m "
              f"(nas {n} saídas comuns, até {t1[n-1]:.1f} Myr)")
        ax[2].plot(t1[:n], d, color="#4c72b0")
ax[1].set_xlabel("tempo (Myr)"); ax[1].set_ylabel("soerguimento máximo (m)"); ax[1].legend(fontsize=8)
ax[1].set_title("(b) Crameri caso 2", fontsize=10)
ax[2].axhline(0, color="0.6", lw=0.8)
ax[2].set_xlabel("tempo (Myr)"); ax[2].set_ylabel("Metal − direto (m)")

ax[2].set_title("(c) Crameri: diferença entre as duas rodadas", fontsize=10)
for a in ax:
    a.grid(color="0.92")
fig.tight_layout(); fig.savefig(fig_path, dpi=130)
print(f"\nfigura: {fig_path}")
