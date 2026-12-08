"""Figures of the solutions of the v3 campaign in desempenho_cpp_julia_v2.md: Crameri case 2 (the four FSSA weights,
the annulus and the meshes), van Keken 1a and the rifts with and without the weak seed.

    python fig_v3.py [FIELDS.json]

FIELDS.json is the output of fields_v3.py (run on Hypatia, tens of MB). Given, it is reduced to data/v3/campos.json
(the comparisons, the uplift and vrms curves and the surfaces at a few times), which the figures read; without it,
the figures are drawn from data/v3/campos.json. Prints the numbers that the text quotes.
"""
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parents[2]
DATA, FIG = HERE / "data/v3", HERE / "figures/v3"
EX = HERE.parents[1] / "examples/Crameri2012_case2"
JL, CPP, JL2, CPP2, INK, GRID = "#2a78d6", "#eb6834", "#8fb9ec", "#f3ad8a", "#52514e", "#e4e3de"
REFC = {"I2VES": "#7d7b74", "STAGYY": "#a9a79f", "UNDERWORLD": "#cfcdc6"}
REFN = {"I2VES": "I2VES", "STAGYY": "StagYY", "UNDERWORLD": "Underworld"}
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8.5, "axes.edgecolor": GRID, "axes.labelcolor": INK,
                     "xtick.color": INK, "ytick.color": INK, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
                     "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False, "savefig.dpi": 200,
                     "savefig.bbox": "tight", "lines.linewidth": 1.6, "figure.constrained_layout.use": True})
TIMES = (5, 10, 15, 20, 25, 30)

if len(sys.argv) > 1:
    big = json.load(open(sys.argv[1]))
    small = {"compare": big["compare"], "uplift": big["uplift"], "vrms": big["vrms"], "surface": {}}
    for run, s in big["surface"].items():
        t = np.array(s["t_myr"])
        idx = sorted({int(np.argmin(abs(t - x))) for x in (0,) + TIMES if x <= t[-1] + 0.3})
        k = max(1, len(s["x_km"]) // 1200)                     # at most about 1200 points (1 km)
        small["surface"][run] = {"x_km": s["x_km"][::k], "t_myr": [s["t_myr"][i] for i in idx],
                                 "surface_m": [[round(z) for z in s["surface_m"][i][::k]] for i in idx]}
    json.dump(small, open(DATA / "campos.json", "w"))
d = json.load(open(DATA / "campos.json"))
refs = {k: np.loadtxt(EX / f"{k}.txt", delimiter=",") for k in REFC}


def curve(run, key="uplift_m"):
    u = d["uplift"][run]
    return np.array(u["t_myr"]), np.array(u[key])


def refs_plot(ax):
    for k, r in refs.items():
        ax.plot(r[:, 0], r[:, 1], color=REFC[k], lw=1.1, label=REFN[k])


def at(run, times=(5, 10, 15, 20, 21)):
    t, u = curve(run)
    return [round(float(u[np.argmin(abs(t - x))])) for x in times]


# ---- Crameri: the two codes and the two FSSA weights (job 342291) ------------------------------------------------
runs = [("crameri/cpp", CPP, "-", "C++, FSSA corrigido"), ("crameri/jll", JL, "-", "Julia, FSSA nominal"),
        ("crameri/cpp_old", CPP2, "--", "C++ antigo (ggciag main), bug 7"),
        ("crameri/jll_fssa_legacy", JL2, "--", "Julia, fssa_legacy")]
fig, (a, b) = plt.subplots(1, 2, figsize=(7.6, 2.9))
refs_plot(a)
for run, c, ls, lab in runs:
    t, u = curve(run)
    a.plot(t, u, color=c, ls=ls, label=lab)
    print("Crameri", run, "uplift at 5, 10, 15, 20, 21 Myr:", at(run))
for (ra, rb, c, lab) in (("crameri/jll", "crameri/cpp", JL, "Julia − C++ (FSSA nominal)"),
                         ("crameri/jll_fssa_legacy", "crameri/cpp_old", JL2, "Julia legacy − C++ antigo")):
    ta, ua = curve(ra); tb, ub = curve(rb)
    b.plot(ta, ua - np.interp(ta, tb, ub), color=c, label=lab)
    print("Crameri", lab, "max |diff| m:", round(float(np.max(abs(ua - np.interp(ta, tb, ub)))), 1))
a.set_xlim(0, 21); a.set_ylim(0, None); a.set_xlabel("tempo (Myr)"); a.set_ylabel("soerguimento máximo (m)")
a.legend(fontsize=6.8, loc="lower right"); a.set_title("(a) soerguimento sobre a pluma", loc="left")
b.axhline(0, color=INK, lw=0.6); b.set_xlim(0, 21); b.set_xlabel("tempo (Myr)"); b.set_ylabel("diferença (m)")
b.legend(fontsize=7); b.set_title("(b) Julia menos C++, com o mesmo peso", loc="left")
fig.savefig(FIG / "crameri_v3.png"); plt.close(fig)

for run in d["uplift"]:
    t, u = curve(run)
    rms = []
    for k, r in refs.items():
        sel = (t >= r[:, 0].min()) & (t <= r[:, 0].max())
        rms.append(round(float(np.sqrt(np.mean((u[sel] - np.interp(t[sel], r[:, 0], r[:, 1])) ** 2)))))
    print(f"  {run:28s} RMS against I2VES, StagYY, Underworld (m): {rms}")

# ---- Crameri in the annulus against the box (job 342298) ---------------------------------------------------------
fig, (a, b) = plt.subplots(1, 2, figsize=(7.6, 2.9))
refs_plot(a)
for run, c, ls, lab in (("b2/crameri/cpp", CPP, "--", "C++, caixa"), ("b2/crameri/jll", JL, "--", "Julia, caixa"),
                        ("b2/crameri_annulus/cppa", CPP, "-", "C++, anel"), ("b2/crameri_annulus/jll", JL, "-", "Julia, anel")):
    t, u = curve(run)
    a.plot(t, u, color=c, ls=ls, label=lab)
    print("annulus/box", run, at(run))
for code, c, lab in (("cpp", CPP, "C++"), ("jll", JL, "Julia")):
    ta, ua = curve(f"b2/crameri_annulus/{'cppa' if code == 'cpp' else 'jll'}"); tb, ub = curve(f"b2/crameri/{code}")
    b.plot(ta, ua - np.interp(ta, tb, ub), color=c, label=f"{lab}: anel − caixa")
ta, ua = curve("b2/crameri_annulus/jll"); tb, ub = curve("b2/crameri_annulus/cppa")
b.plot(ta, ua - np.interp(ta, tb, ub), color=INK, lw=1, label="anel: Julia − C++")
a.set_xlim(0, 21); a.set_ylim(0, None); a.set_xlabel("tempo (Myr)"); a.set_ylabel("soerguimento máximo (m)")
a.legend(fontsize=6.8, loc="lower right"); a.set_title("(a) soerguimento sobre a pluma", loc="left")
b.axhline(0, color=INK, lw=0.6); b.set_xlim(0, 21); b.set_xlabel("tempo (Myr)"); b.set_ylabel("diferença (m)")
b.legend(fontsize=7); b.set_title("(b) efeito da curvatura", loc="left")
fig.savefig(FIG / "crameri_anel_v3.png"); plt.close(fig)

# ---- Crameri on three meshes, Julia (job 342299) -----------------------------------------------------------------
fig, (a, b) = plt.subplots(1, 2, figsize=(7.6, 2.9))
refs_plot(a)
meshes = (("b2/malhas/crameri", CPP, "10 × 5 km (281 × 169)"), ("b2/malhas/crameri_refined", JL, "refinada (541 × 241)"),
          ("b2/malhas/crameri_fine", INK, "2,5 km (1121 × 341)"))
for run, c, lab in meshes:
    t, u = curve(run)
    a.plot(t, u, color=c, label=lab)
    print("meshes", run, at(run, (5, 10, 15, 20)))
tf, uf = curve("b2/malhas/crameri_fine")
for run, c, lab in meshes[:2]:
    t, u = curve(run)
    sel = t <= tf[-1]
    diff = u[sel] - np.interp(t[sel], tf, uf)
    b.plot(t[sel], diff, color=c, label=f"{lab} − 2,5 km")
    print("meshes", run, "minus fine: RMS", round(float(np.sqrt(np.mean(diff ** 2))), 1), "m, max", round(float(abs(diff).max()), 1))
a.set_xlim(0, 21); a.set_ylim(0, None); a.set_xlabel("tempo (Myr)"); a.set_ylabel("soerguimento máximo (m)")
a.legend(fontsize=6.8, loc="lower right"); a.set_title("(a) soerguimento sobre a pluma", loc="left")
b.axhline(0, color=INK, lw=0.6); b.set_xlim(0, 21); b.set_xlabel("tempo (Myr)"); b.set_ylabel("diferença (m)")
b.legend(fontsize=7); b.set_title("(b) diferença para a malha de 2,5 km", loc="left")
fig.savefig(FIG / "crameri_malhas_v3.png"); plt.close(fig)

# ---- van Keken 1a: vrms in the units of the paper ----------------------------------------------------------------
# velocity scale drho g h^2 / eta = 1000 * 10 * 1e5^2 / 1e21 = 1e-7 m/s; time scale eta / (drho g h) = 1e12 s
MYR = 3.15576e13
fig, ax = plt.subplots(figsize=(5.2, 2.8))
for run, c, ls, lab in (("b2/vk2d/cpp", CPP, "-", "C++, 2D"), ("b2/vk2d/jll", JL, ":", "Julia, 2D"),
                        ("b2/vk3d_q2d/cpp", CPP2, "-", "C++, 3D quase 2D"), ("b2/vk3d_q2d/jll", JL2, ":", "Julia, 3D quase 2D")):
    v = d["vrms"][run]
    t, w = np.array(v["t_myr"]) * MYR / 1e12, np.array(v["vrms"]) / 1e-7
    ax.plot(t, w, color=c, ls=ls, label=lab)
    i = int(np.argmax(w))
    print(f"van Keken {run}: first peak vrms {w[i]:.6f} at t = {t[i]:.1f} (outputs every {np.diff(t).mean():.1f})")
ax.plot([208.99], [0.003091], "k*", ms=8, label="van Keken et al. (1997): 0,003091 em t = 208,99")
ax.set_xlabel("tempo (adimensional)"); ax.set_ylabel("$v_{rms}$ (adimensional)"); ax.set_xlim(0, 2000)
ax.legend(fontsize=7)
fig.savefig(FIG / "vankeken_v3.png"); plt.close(fig)

# ---- rifts with and without the weak seed -------------------------------------------------------------------------
def surf(run, time):
    s = d["surface"][run]
    t = np.array(s["t_myr"]); i = int(np.argmin(abs(t - time)))
    z = np.array(s["surface_m"])
    return np.array(s["x_km"]), (z[i] - z[0]) / 1e3, t[i]


def centre(x, z):
    m = z < min(-0.5, z.min() / 2)
    return float(np.sum(x[m] * z[m]) / np.sum(z[m])) if m.any() else float("nan")


fig, axes = plt.subplots(2, 2, figsize=(7.6, 4.6), sharex=True)
for ax, time in zip(axes[0], (10, 20)):
    for run, c, ls, lab in (("completa/cpp", CPP, "-", "C++, sem seed"), ("completa/jll", JL, "-", "Julia, sem seed"),
                            ("seed/completa/cpp", INK, "-", "C++, com seed"), ("seed/completa/jll", JL2, "--", "Julia, com seed")):
        if run not in d["surface"]:
            continue
        x, z, tt = surf(run, time)
        ax.plot(x, z, color=c, ls=ls, lw=1.2, label=lab)
        print(f"rft_sed_melt {run} at {tt:.1f} Myr: deepest {z.min():.1f} km, centre {centre(x, z):.0f} km")
    ax.set_title(f"rft_sed_melt, {time} Myr", loc="left")
for ax, runs in zip(axes[1], ((("seed/rs/coarse", CPP, "5 km"), ("seed/rs/refined", JL, "refinada"), ("seed/rs/fine", INK, "1 km")),
                              (("seed/rs/none", INK, "sem processos"), ("seed/rs/theunissen", CPP, "theunissen"),
                               ("seed/rs/fastscape", JL, "FastScape")))):
    for run, c, lab in runs:
        x, z, tt = surf(run, 30)
        ax.plot(x, z, color=c, lw=1.2, label=lab)
        print(f"{run} at {tt:.1f} Myr: deepest {z.min():.1f} km, centre {centre(x, z):.0f} km, highest {z.max():.1f} km")
axes[1, 0].set_title("malhas, com seed, 30 Myr", loc="left"); axes[1, 1].set_title("superfície, com seed, 2 km, 30 Myr", loc="left")
for ax in axes.ravel():
    ax.set_xlim(300, 900); ax.legend(fontsize=7)
for ax in axes[:, 0]:
    ax.set_ylabel("variação da altitude (km)")
for ax in axes[1]:
    ax.set_xlabel("x (km)")
fig.savefig(FIG / "seed_v3.png"); plt.close(fig)
