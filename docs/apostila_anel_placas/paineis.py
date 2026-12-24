"""Quadros de 3 painéis (temperatura | anomalia térmica | litologia) no formato do vídeo dos anéis.

python paineis.py SAIDA.png PASTA MYR [MYR ...] [--amax 600] [--titulo T] [--zoom]
Uma linha por instante. Anel completo: anéis; setor de 90 graus: setor. --zoom: janela de +-900 km e 1000 km em torno da fossa.
"""
import argparse
from pathlib import Path
import numpy as np, zarr, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
ap = argparse.ArgumentParser(); ap.add_argument("saida"); ap.add_argument("pasta"); ap.add_argument("tempos", nargs="+", type=float)
ap.add_argument("--amax", type=float, default=600); ap.add_argument("--titulo", default=""); ap.add_argument("--zoom", action="store_true"); ap.add_argument("--rotulos", default="")
a = ap.parse_args(); P = Path(a.pasta).expanduser(); g = lambda n: zarr.open(str(P / f"{n}.zarr"), mode="r")
par = dict(l.split("=", 1) for l in open(P / "param.txt") if "=" in l and l[0] != "#"); par = {k.strip(): v.split("#")[0].strip() for k, v in par.items()}
R = float(par["outer_radius"]); TC = float(par["temperature_difference"]); T, V, Q = g("temperature"), g("velocity"), g("particles_trajectories")
x, z = np.asarray(T["x"], float), np.asarray(T["z"], float); t = np.asarray(T["time"], float); anel = float(par["angular_span"]) > 359; AR = 60e3 if R > 6.4e6 else 0.0
th0 = 0.0 if anel else x[-1] / R / 2; m = z <= -AR + 1; LX = x[-1]
xf = 0.45 * LX; th0 = xf / R if a.zoom else th0
pol = lambda x_, z_: ((R + z_) * np.sin(x_ / R - th0) / 1e3, ((R + z_) * np.cos(x_ / R - th0) - (0 if anel and not a.zoom else R - AR)) / 1e3)
X, Y = pol(x[None], z[:, None]); w = np.gradient(x)[None]; tem_lito = (P / "lithology.zarr").exists()
nl = int(par["n_interfaces"]) + 1
if nl == 9:   # placas: camadas de material agrupadas
    NOM = ["manto inferior", "manto superior", "litosfera oceânica", "crosta oceânica", "litosfera continental", "crosta continental"]
    COR = ["#2f6b4f", "#a9d3a4", "#7fa3c7", "#12b886", "#4f8a5b", "#b5543a"]; G = np.array([0, 1, 2, 3, 1, 4, 4, 5, -1])
elif nl == 3: NOM = ["manto inferior", "manto superior", "litosfera"]; COR = ["#2f6b4f", "#a9d3a4", "#b5543a"]; G = np.arange(3)
else: NOM = None
if a.zoom: fw, fh, lim = 18, 2.75, (-900, 900, -1000, 40)
elif anel: fw, fh, lim = 18, 4.6, (-6700, 6700, -6700, 6700)
else: fw, fh, lim = 18, 2.35, (-4650, 4650, -4420, 120)
n = len(a.tempos); fig, ax = plt.subplots(n, 3, figsize=(fw, fh * n + .7), squeeze=False, constrained_layout=True, dpi=130, facecolor="white"); C = [None] * 3
for i, tt in enumerate(a.tempos):
    k = int(np.argmin(abs(t[:min(len(t), V["vx"].shape[0], Q["x"].shape[0])] - tt))); te = np.asarray(T["temperature"][k], float); vx, vz = np.asarray(V["vx"][k], float), np.asarray(V["vz"][k], float)
    C[0] = ax[i, 0].pcolormesh(X[m], Y[m], te[m], cmap="inferno", vmin=0, vmax=TC, shading="gouraud", rasterized=True)
    an = te - ((te * w)[:, :-1].sum(1) / w[:, :-1].sum())[:, None]
    C[1] = ax[i, 1].pcolormesh(X[m], Y[m], an[m], cmap="RdBu_r", vmin=-a.amax, vmax=a.amax, shading="gouraud", rasterized=True)
    if NOM is None:                                               # um só material: partículas pela profundidade inicial
        px, pz, p0 = (np.asarray(q, float) for q in (Q["x"][k], Q["z"][k], Q["z"][0])); s = np.random.default_rng(0).permutation(len(px)); s = s[pz[s] > -900e4]; s = s[(pz[s] != -999)]
        C[2] = ax[i, 2].scatter(*pol(px[s], pz[s]), c=-p0[s] / 1e3, s=1.8, cmap="turbo", vmin=0, vmax=-z[0] / 1e3, linewidths=0, rasterized=True)
    elif tem_lito:
        L = g("lithology"); kl = int(np.argmin(abs(np.asarray(L["time"], float) - t[k]))); li = G[np.asarray(L["lithology"][kl]).astype(int)].astype(float); li[li < 0] = np.nan
        lx, lz = np.asarray(L["x"], float), np.asarray(L["z"], float); A, B = pol(lx[None], lz[:, None])
        C[2] = ax[i, 2].pcolormesh(A, B, li, cmap=ListedColormap(COR), vmin=-.5, vmax=len(COR) - .5, shading="nearest", rasterized=True)
    else:
        px, pz, l = np.asarray(Q["x"][k], float), np.asarray(Q["z"][k], float), G[np.asarray(Q["lithology"][k]).astype(int)]; s = (pz != -999) & (l >= 0)
        C[2] = ax[i, 2].scatter(*pol(px[s], pz[s]), c=l[s], s=2.6, cmap=ListedColormap(COR), vmin=-.5, vmax=len(COR) - .5, linewidths=0, rasterized=True)
    # setas em pontos igualmente espaçados, também na malha refinada
    d = 90e3 if a.zoom else 480e3; xa = np.arange(d / 2, LX, d); za = np.arange(z[0] + (60e3 if a.zoom else 200e3), -AR - 20e3, 90e3 if a.zoom else 360e3)
    if a.zoom: xa = xa[abs(xa - xf) < 900e3]; za = za[za > -AR - 1000e3]
    ia, ja = np.searchsorted(x, xa).clip(0, len(x) - 1), np.searchsorted(z, za).clip(0, len(z) - 1); xa, za = x[ia], z[ja]; XA, ZA = np.meshgrid(xa, za); u, v = vx[np.ix_(ja, ia)] * 3.156e9, vz[np.ix_(ja, ia)] * 3.156e9; th = XA / R - th0
    rr = np.hypot(vx[m], vz[m]).max() * 3.156e9; esc = max(np.hypot(u, v).max(), 1e-9)
    ax[i, 0].quiver(*pol(XA, ZA), u * np.cos(th) + v * np.sin(th), -u * np.sin(th) + v * np.cos(th), color="white", width=.0022, scale=esc * (22 if anel or a.zoom else 25), alpha=.85)
    rot = a.rotulos.split("|")[i] if a.rotulos else ""; ax[i, 0].set_title(f"{rot + ', ' if rot else ''}t = {max(t[k], 0):.0f} Myr; |v| máx = {rr:.1f} cm/ano", fontsize=13, loc="left")
    for q in ax[i]: q.set(aspect="equal", xlim=lim[:2], ylim=lim[2:]); q.tick_params(labelsize=9); [q.spines[b].set_visible(False) for b in ("top", "right")]
    if i == 0: ax[0, 1].set_title("anomalia térmica", fontsize=13); ax[0, 2].set_title("litologia" if NOM else "material (profundidade inicial)", fontsize=13)
    if i == n - 1: [q.set_xlabel("km", fontsize=10) for q in ax[i]]
    ax[i, 0].set_ylabel("km", fontsize=10)
kw = dict(fraction=.045 if n == 1 else .03, pad=.015, aspect=22 if n == 1 else 35, shrink=.9)
fig.colorbar(C[0], ax=ax[:, 0], **kw).set_label("temperatura (°C)", fontsize=11); fig.colorbar(C[1], ax=ax[:, 1], extend="both", **kw).set_label("anomalia de temperatura (°C)", fontsize=11)
cb = fig.colorbar(C[2], ax=ax[:, 2], ticks=range(len(COR)) if NOM else None, **kw)
if NOM: cb.ax.set_yticklabels(NOM, fontsize=10)
else: cb.set_label("profundidade inicial da partícula (km)", fontsize=11)
if a.titulo: fig.suptitle(a.titulo, fontsize=15)
fig.savefig(a.saida); print(a.saida)
