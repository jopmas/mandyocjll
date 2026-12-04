"""Plots the zarr outputs of an annulus scenario (geometry = annulus) in physical coordinates:
python plot_annulus.py FOLDER [STEP]

Temperature, viscosity and speed of the last output (or of STEP), saved in FOLDER/annulus_<step>.png. The mesh
variables are written on the logical mesh (x: arc length at the outer radius, z: radius - outer radius); here they
are drawn at X = r sin(theta), Z = r cos(theta), with theta = (x - lx/2)/R_outer (attributes of the zarr stores).
Needs numpy, matplotlib, xarray and zarr (conda environment of tapIOca).
"""
import sys
from pathlib import Path

import matplotlib
import numpy as np
import xarray as xr

matplotlib.use("Agg")
import matplotlib.pyplot as plt

folder = Path(sys.argv[1])
ds = xr.merge([xr.open_zarr(folder / f"{v}.zarr") for v in ("temperature", "viscosity", "velocity")], compat="override",
              combine_attrs="override")
if ds.attrs.get("geometry") != "annulus":
    sys.exit("not an annulus scenario (attribute geometry of the zarr stores)")
i = -1 if len(sys.argv) < 3 else int(np.flatnonzero(ds.step.values == int(sys.argv[2]))[0])
d = ds.isel(time=i).load()
R_out, lx = ds.attrs["outer_radius"], ds.attrs["lx"]
if abs(ds.attrs["angular_span_degrees"] - 360) < 1e-6:     # full ring: the last column is the first one
    d = d.copy()
    for v in d.data_vars:
        if "x" in d[v].dims:
            d[v][dict(x=-1)] = d[v].isel(x=0).values
theta = (d.x.values - lx / 2) / R_out
r = R_out + d.z.values
Th, R = np.meshgrid(theta, r)
X, Z = R * np.sin(Th) / 1e3, R * np.cos(Th) / 1e3
speed = np.hypot(d.vx, d.vz).values * 100 * 365.25 * 24 * 3600
fields = [("Temperature [$^o$C]", d.temperature.values, "inferno"),
          ("log$_{10}$ viscosity [Pa s]", np.log10(np.where(d.viscosity > 0, d.viscosity, np.nan)), "magma"),
          ("Speed [cm/yr]", speed, "plasma")]
fig, axes = plt.subplots(1, len(fields), figsize=(6 * len(fields), 5.5), constrained_layout=True)
for ax, (title, values, cmap) in zip(axes, fields):
    im = ax.pcolormesh(X, Z, values, cmap=cmap, shading="gouraud")
    fig.colorbar(im, ax=ax, label=title, shrink=0.8)
    ax.set_aspect("equal"); ax.set_axis_off()
# velocity arrows: tangential (vx, along increasing theta) and radial (vz) to Cartesian
k = max(1, d.sizes["x"] // 48); q = max(1, d.sizes["z"] // 12)
ut, ur = d.vx.values, d.vz.values
VX = ut * np.cos(Th) + ur * np.sin(Th)
VZ = -ut * np.sin(Th) + ur * np.cos(Th)
axes[-1].quiver(X[::q, ::k], Z[::q, ::k], VX[::q, ::k], VZ[::q, ::k], color="w", width=0.002)
fig.suptitle(f"{folder.resolve().name}: {float(d.time):.4g} Myr (step {int(d.step)})")
out = folder / f"annulus_{int(d.step)}.png"
fig.savefig(out, dpi=110)
print(out)
