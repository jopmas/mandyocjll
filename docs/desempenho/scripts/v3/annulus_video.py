"""Video of the Crameri case 2 in a segment of annulus (v3, job 342298), C++ beside Julia, in physical coordinates:
the viscosity (top) and the particles (bottom), to see their convection: the mantle particles in bands of their
initial depth (100 km), the plume in red and the lid in blue.

    python annulus_video.py RUN OUT.mp4 [--fps 15] [--jobs 8]

RUN has cppa/ (the C++ with the annulus) and jll/ (the Julia), each with viscosity.zarr and
particles_trajectories.zarr (one particle per element). The C++ run of the campaign wrote ASCII; its stores come from
tools/txt2zarr.py of mandyoc_jpm, the same that the code writes now with zarr_output = True. Each frame is an output
of the Julia and the output of the C++ nearest in time. The initial depth of each particle, which sets its band, is
that of the first output of its code (the ids of the C++ are numbered per rank). The two codes write x as the arc
length at the outer radius and z = r - outer radius; the plot uses X = r sin(theta), Z = r cos(theta),
theta = (x - lx/2)/outer radius (attributes of the zarr stores).
Needs numpy, matplotlib, xarray, zarr and ffmpeg (conda environment tapioca).
"""
import argparse
import shutil
import subprocess
import sys
import tempfile
from multiprocessing import Pool
from pathlib import Path

import matplotlib
import numpy as np
import xarray as xr

matplotlib.use("Agg")
import matplotlib.pyplot as plt

# layers of the Crameri case 2 (interfaces: plume bottom, plume top, mantle top, lid top): mantle below the plume,
# plume, mantle, lid, air
BAND = 100e3                                                    # thickness of the bands of the mantle (m)
COLORS = {"band0": "#c9c9c9", "band1": "#6f7f8f", "plume": "#d62728", "lid": "#1f4e79"}
CODES = [("cppa", "C++ (mandyoc_jpm, spherical_shell)"), ("jll", "Julia (mandyocjll)")]


def physical(x, z, R, lx):
    theta = (x - lx / 2) / R
    r = R + z
    return r * np.sin(theta) / 1e3, (r * np.cos(theta) - R) / 1e3


def colors(layers, depth0):
    """Colour of each particle: plume, lid, or the band of its initial depth (mantle)."""
    band = np.floor(np.nan_to_num(depth0) / BAND).astype(int) % 2
    c = np.where(band == 0, COLORS["band0"], COLORS["band1"]).astype(object)
    c[layers == 1] = COLORS["plume"]
    c[layers == 3] = COLORS["lid"]
    return c


def frame(args):
    k, run, out, frames = args
    fig, axes = plt.subplots(2, 2, figsize=(16, 7.2), constrained_layout=True)
    for col, (code, name) in enumerate(CODES):
        i = frames[code][k]
        v = xr.open_zarr(run / code / "viscosity.zarr")
        R, lx = v.attrs["outer_radius"], v.attrs["lx"]
        Xg, Zg = physical(*np.meshgrid(v.x.values, v.z.values), R, lx)
        visc = v.viscosity.isel(time=i).values
        p = xr.open_zarr(run / code / "particles_trajectories.zarr")
        q = p.isel(time=i)
        x, z, layer = q.x.values, q.z.values, q.lithology.values
        depth0 = -p.z.isel(time=0).values
        ok = (layer >= 0) & (layer != 4)                            # removed particles (-1) and air (4)
        ax = axes[0, col]
        im = ax.pcolormesh(Xg, Zg, np.log10(np.where(visc > 0, visc, np.nan)), cmap="viridis", vmin=18, vmax=23,
                           shading="gouraud", rasterized=True)
        ax.set_title(f"{name}: {float(v.time[i]):.2f} Myr (passo {int(v.step[i])})")
        X, Z = physical(x[ok], z[ok], R, lx)
        axes[1, col].scatter(X, Z, c=colors(layer[ok], depth0[ok]), s=1.2, linewidths=0, rasterized=True)
        for a in axes[:, col]:
            a.set_aspect("equal"); a.set_xlim(Xg.min(), Xg.max()); a.set_ylim(Zg.min(), 0); a.set_axis_off()
    fig.colorbar(im, ax=axes[0, :], label="log$_{10}$ viscosidade [Pa s]", shrink=0.8)
    handles = [plt.Line2D([], [], ls="", marker="o", color=c, label=n) for c, n in
               [(COLORS["plume"], "pluma"), (COLORS["band0"], "manto (faixas de 100 km"),
                (COLORS["band1"], "da profundidade inicial)"), (COLORS["lid"], "litosfera (lid)")]]
    axes[1, 1].legend(handles=handles, loc="lower right", fontsize=9, frameon=False)
    fig.suptitle("Crameri et al. (2012), caso 2, em segmento de anel (25,2°): uma partícula por elemento", fontsize=13)
    fig.savefig(out / f"frame_{k:04d}.png", dpi=100)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("run", type=Path)
    ap.add_argument("video", type=Path)
    ap.add_argument("--fps", type=int, default=15)
    ap.add_argument("--jobs", type=int, default=8)
    a = ap.parse_args()
    times = {code: xr.open_zarr(a.run / code / "viscosity.zarr").time.values.astype(float) for code, _ in CODES}
    frames = {"jll": np.arange(len(times["jll"]))}
    frames["cppa"] = np.array([int(np.argmin(abs(times["cppa"] - t))) for t in times["jll"]])
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        args = [(k, a.run, tmp, frames) for k in range(len(times["jll"]))]
        with Pool(a.jobs) as pool:
            for n, _ in enumerate(pool.imap(frame, args)):
                if n % 25 == 0:
                    print(f"frame {n}/{len(args)}", flush=True)
        ffmpeg = shutil.which("ffmpeg") or str(Path(sys.prefix) / "bin" / "ffmpeg")   # of the environment
        subprocess.run([ffmpeg, "-y", "-loglevel", "error", "-framerate", str(a.fps), "-i", str(tmp / "frame_%04d.png"),
                        "-vf", "pad=ceil(iw/2)*2:ceil(ih/2)*2", "-c:v", "libx264", "-pix_fmt", "yuv420p", "-crf", "20",
                        str(a.video)], check=True)
    print(a.video)


if __name__ == "__main__":
    main()
