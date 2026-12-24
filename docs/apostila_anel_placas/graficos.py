"""Gráficos da apostila: ponta da placa e convergência (medidas.json) e fluxo a 660 km nos anéis."""
import json, sys
from pathlib import Path
import numpy as np, zarr, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": "Helvetica Neue", "font.size": 11, "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "grid.color": "#e6e6e6", "axes.edgecolor": "#999999", "axes.axisbelow": True, "figure.dpi": 150})
M = json.load(open("medidas.json")); C = ["#257de0", "#f47230", "#00b894", "#f2a600", "#6a4ce2", "#008a17"]; E = ["-", "--", "-.", (0, (1, 1.2)), (0, (5, 1, 1, 1, 1, 1)), "-"]
def ponta(arq, casos, titulo, ate=60):
    f, a = plt.subplots(1, 2, figsize=(11, 3.9), constrained_layout=True)
    for i, (r, n) in enumerate(casos):
        d = M[r]; t, P, V = (np.array(d[k]) for k in "tPC"); P = np.where(P > 0, P, np.nan)
        a[0].plot(t, P, color=C[i], ls=E[i], lw=2, label=n); k = np.ones(3) / 3; a[1].plot(t[3:-1], np.convolve(V, k, "same")[3:-1], color=C[i], ls=E[i], lw=2)
    a[0].invert_yaxis(); a[0].axhline(410, color="#999999", lw=.8); a[0].axhline(660, color="#999999", lw=.8); a[0].text(.3, 400, "410 km", fontsize=8.5, color="#666666", va="bottom"); a[0].text(.3, 650, "660 km", fontsize=8.5, color="#666666", va="bottom")
    a[0].set(xlabel="tempo (Myr)", ylabel="profundidade da ponta da placa (km)", xlim=(0, ate)); a[1].set(xlabel="tempo (Myr)", ylabel="convergência na fossa (cm/ano)", xlim=(0, ate)); a[1].axhline(0, color="#999999", lw=.8)
    f.legend(loc="outside lower center", ncol=3, frameon=False, fontsize=10.5); f.suptitle(titulo, fontsize=12.5); f.savefig(f"figuras/{arq}.png"); plt.close(f)
ponta("g_reacao", [("sem_ecl_150", "sem reação"), ("ecl_150", "eclogito por uma reta P–T"), ("tab2_150", "fácies do MAGEMin")], "Reação da crosta oceânica (placa inicial de 150 km, crosta de 15 km, malha grossa)")
ponta("g_crostas", [("tab2_150", "basalto atual, 15 km"), ("prot_s1", "Proterozoico, 13,8 km"), ("arq_s1", "Arqueano, 24,3 km"), ("arq_15", "composição arqueana, 15 km"), ("morb_24", "basalto atual, 24,3 km")], "Composição e espessura da crosta oceânica (malha grossa)")
ponta("g_fases", [("tab2_150", "15 km, sem fases"), ("fase_s1", "15 km, fases"), ("lat_s1", "15 km, fases e calor latente"), ("morb_24", "24,3 km, sem fases"), ("fase_24", "24,3 km, fases"), ("lat_24", "24,3 km, fases e calor latente")], "Transições de 410 e 660 km e calor latente (malha grossa)")
ponta("g_malha", [("lat_s1", "malha grossa, C++"), ("ctl15_jl", "malha grossa, Julia"), ("cref15_lat", "malha refinada, C++"), ("ref15_lat", "malha refinada, Julia")], "Efeito da malha e do código (crosta de 15 km, fases e calor latente)")
ponta("g_7km", [("ref7_sem", "sem fases"), ("ref7_fase", "fases"), ("ref7_lat", "fases e calor latente")], "Crosta oceânica de 7 km (malha refinada, Julia)")
YR = 3.15576e9; f, a = plt.subplots(1, 2, figsize=(11, 3.9), constrained_layout=True, width_ratios=[1, 1.3])
for i, (r, n) in enumerate([("sem", "sem fases"), ("fase", "fases (−2,5 MPa/K a 660 km)"), ("latente", "fases e calor latente"), ("forte", "660 km exagerada (−10 MPa/K)")]):
    V = zarr.open(str(Path.home() / f"opt/anel_fases/{r}/velocity.zarr"), mode="r"); t = np.asarray(V["time"], float); j = int(np.argmin(abs(np.asarray(V["z"], float) + 660e3))); w = np.abs(np.asarray(V["vz"][:, j], float))[:, :-1].mean(1) * YR
    [q.plot(t, w, color=C[i], ls=E[i], lw=2, label=n if q is a[0] else None) for q in a]; print(r, "pico %.2f" % w.max(), ["%.3f" % (np.trapezoid(np.interp(np.linspace(*p, 400), t, w), np.linspace(*p, 400)) / (p[1] - p[0])) for p in ((0, 100), (100, 400), (400, 800), (800, 1230))])
a[0].set(xlim=(0, 200), ylim=(0, None), xlabel="tempo (Myr)", ylabel="|v radial| média a 660 km (cm/ano)", title="primeiros 200 Myr"); a[1].set(xlim=(200, 1240), ylim=(0, .15), xlabel="tempo (Myr)", title="200 a 1240 Myr (outra escala)"); f.legend(loc="outside lower center", ncol=4, frameon=False, fontsize=10.5); f.savefig("figuras/g_aneis.png")
