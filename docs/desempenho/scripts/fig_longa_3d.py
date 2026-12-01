"""Results of the long 3D validation (model2 in SI, MUMPS, 50 Myr, 5000 steps): the strain rate and the isotherms in a
section at the middle of y, and the cost along the run (nonlinear iterations per step from FD.out, seconds per step
from the times when the outputs were written).

    python fig_longa_3d.py RUN OUT

RUN has FD.out, temperature.zarr and strain_rate.zarr (with the modification times of the chunks kept, e.g. rsync -a).
"""
import re
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import zarr

sys.path.insert(0, str(Path(__file__).resolve().parent))
import estilo as es

run, out = Path(sys.argv[1]), Path(sys.argv[2]); out.mkdir(parents=True, exist_ok=True)
T, E = (zarr.open(run / f"{n}.zarr", mode="r") for n in ("temperature", "strain_rate"))
x, z, time = T["x"][:] / 1e3, T["z"][:] / 1e3 + es.TOP, T["time"][:]
j = T["y"].shape[0] // 2

# 1. sections
times = [0, 10, 25, 50]
fig, axes = plt.subplots(len(times), 1, figsize=(12, 2.6 * len(times) + 0.6), sharex=True, layout="constrained")
for k, (ax, t) in enumerate(zip(axes, times)):
    i = int(np.argmin(np.abs(time - t)))
    e = np.log10(np.maximum(np.asarray(E["strain_rate"][i][:, j, :]), 1e-22))
    im = ax.pcolormesh(x, z, e, cmap="magma", vmin=-18, vmax=-14, shading="gouraud", rasterized=True)
    cs = ax.contour(x, z, np.asarray(T["temperature"][i][:, j, :]), levels=es.ISOTHERMS, colors="white", linewidths=1.0)
    if k == 0:
        ax.clabel(cs, fmt="%.0f°C", fontsize=7, manual=[(300, -33), (300, -65), (300, -130)])
    ax.set_ylim(-200, 5); ax.set_ylabel("Depth [km]")
    ax.set_title(f"{'abcd'[k]}) Time = {time[i]:.2f} Myr", loc="left", fontsize=10)
axes[-1].set_xlabel("Distance [km]")
fig.colorbar(im, ax=axes, label=r"log$_{10}$ strain rate [s$^{-1}$]", shrink=0.6)
fig.savefig(out / "longa_3d_secoes.png", dpi=150)
plt.close(fig)

# 2. cost along the run
steps = [(int(m[1]), float(m[2]), int(m[3])) for m in
         re.finditer(r"(?m)^step (\d+): t = ([\d.e+]+) yr, dt = [\d.e+]+ yr, (\d+) nonlinear", (run / "FD.out").read_text(errors="ignore"))]
s, t_yr, it = (np.array(v) for v in zip(*steps))
chunks = sorted(((int(f.name.split(".")[0]), f.stat().st_mtime) for f in (run / "temperature.zarr" / "temperature").glob("*.0.0.0")))
written = np.array([m for _, m in chunks]); out_steps = np.asarray(T["step"][:])[[c for c, _ in chunks]]
per_step = np.diff(written) / np.diff(out_steps)
mid_time = 0.5 * (time[[c for c, _ in chunks]][1:] + time[[c for c, _ in chunks]][:-1])
fig, ax = plt.subplots(1, 2, figsize=(13, 3.6), layout="constrained")
w = 50
ax[0].plot(t_yr / 1e6, it, color="0.75", lw=0.5, label="por passo")
ax[0].plot(t_yr[w - 1:] / 1e6, np.convolve(it, np.ones(w) / w, "valid"), color="#2b6cb0", label=f"média de {w} passos")
ax[0].set_ylabel("iterações não lineares"); ax[0].set_title("a) iterações não lineares por passo", loc="left")
ax[1].plot(mid_time, per_step, color="#c05621", marker="o", ms=2.5)
ax[1].set_ylabel("segundos por passo"); ax[1].set_title("b) tempo por passo (entre duas saídas, 50 passos)", loc="left")
ax[1].set_ylim(0, None)
for a in ax: a.set_xlabel("tempo (Myr)"); a.grid(alpha=0.3); a.set_xlim(0, 50)
ax[0].legend(frameon=False, fontsize=8)
fig.savefig(out / "longa_3d_custo.png", dpi=150)
print(f"iterations: mean {it[1:].mean():.2f}, max {it[1:].max()} at step {s[1:][it[1:].argmax()]}; seconds per step: "
      f"median {np.median(per_step):.1f}, first {per_step[0]:.1f}, last {per_step[-1]:.1f}, total {written[-1] - written[0]:.0f} s")
