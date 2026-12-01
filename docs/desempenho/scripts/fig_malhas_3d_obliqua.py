"""The meshes S, M and L of the 3D solver test (model2: 1600 x 60 x 300 km) in oblique projection: the front face
(x-z) and the top face (x-y, drawn receding at 45 degrees with half of its length, cabinet projection), for a corner of
160 km in x, the whole width in y and the first 160 km in z.

    python fig_malhas_3d_obliqua.py OUT
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

out = Path(sys.argv[1]); out.mkdir(parents=True, exist_ok=True)
L = (1600.0, 60.0, 300.0)                                 # km
MESHES = {"S": (201, 9, 41), "M": (201, 21, 41), "L": (401, 41, 81)}
ZOOM = 160.0                                              # km of x and of depth shown
K = 0.5 * np.array([np.cos(np.radians(45)), np.sin(np.radians(45))])   # y in the projection (cabinet)
FRONT, TOP = "#f4ece4", "#e9e2d0"
num = lambda v: f"{v:g}".replace(".", ",")

fig, axes = plt.subplots(1, 3, figsize=(15, 6.6), layout="constrained")
for ax, (name, (nx, ny, nz)) in zip(axes, MESHES.items()):
    dx, dy, dz = L[0] / (nx - 1), L[1] / (ny - 1), L[2] / (nz - 1)
    W = L[1]
    oy = W * K                                            # offset of the back edge of the top face
    # faces
    ax.fill([0, ZOOM, ZOOM, 0], [0, 0, -ZOOM, -ZOOM], color=FRONT, zorder=0)
    ax.fill([0, ZOOM, ZOOM + oy[0], oy[0]], [0, 0, oy[1], oy[1]], color=TOP, zorder=0)
    # front face: x and z lines
    for x in np.arange(0, ZOOM + 1e-9, dx):
        ax.plot([x, x], [0, -ZOOM], color="0.35", lw=0.5)
        ax.plot([x, x + oy[0]], [0, oy[1]], color="0.35", lw=0.5)          # x lines of the top face
    for z in np.arange(0, ZOOM + 1e-9, dz):
        ax.plot([0, ZOOM], [-z, -z], color="0.35", lw=0.5)
    for y in np.arange(0, W + 1e-9, dy):                                    # y lines of the top face
        p = y * K
        ax.plot([p[0], ZOOM + p[0]], [p[1], p[1]], color="0.35", lw=0.5)
    # outline
    ax.plot([0, ZOOM, ZOOM, 0, 0], [0, 0, -ZOOM, -ZOOM, 0], color="k", lw=1.2)
    ax.plot([0, oy[0], ZOOM + oy[0], ZOOM], [0, oy[1], oy[1], 0], color="k", lw=1.2)
    # axes labels
    ax.annotate("", xy=(ZOOM * 0.55, -ZOOM - 12), xytext=(ZOOM * 0.45, -ZOOM - 12),
                arrowprops=dict(arrowstyle="->", lw=1)); ax.text(ZOOM / 2, -ZOOM - 20, "x (160 km)", ha="center", va="top")
    ax.annotate("", xy=(-10, -ZOOM * 0.55), xytext=(-10, -ZOOM * 0.45),
                arrowprops=dict(arrowstyle="->", lw=1)); ax.text(-16, -ZOOM / 2, "z (160 km)", ha="right", va="center", rotation=90)
    side = oy / 2 + 6 * np.array([-np.sin(np.radians(45)), np.cos(np.radians(45))])   # next to the slanted edge
    ax.text(side[0], side[1], f"y ({W:.0f} km)", ha="center", va="center", rotation=45)
    elements = (nx - 1) * (ny - 1) * (nz - 1)
    ax.set_title(f"malha {name}: {nx} × {ny} × {nz} nós\nΔx = {num(dx)} km, Δy = {num(dy)} km, Δz = {num(round(dz, 2))} km\n"
                 f"{num(elements / 1e3)} mil elementos, {num(round(3 * nx * ny * nz / 1e6, 2))} milhões de incógnitas",
                 fontsize=10)
    ax.set_aspect("equal"); ax.set_xlim(-30, ZOOM + oy[0] + 5); ax.set_ylim(-ZOOM - 35, oy[1] + 8); ax.axis("off")
fig.suptitle("Malhas do teste de solvers 3D (model2, domínio de 1600 × 60 × 300 km): canto de 160 km em x, toda a "
             "largura em y e os primeiros 160 km em z", fontsize=11)
fig.savefig(out / "malhas_3d_obliqua.png", dpi=150, bbox_inches="tight")
print("ok")
