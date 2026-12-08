"""Video of the Crameri case 2 in a segment of annulus (v3, job 342298), C++ beside Julia, in physical coordinates:
the viscosity (top) and the particles (bottom), to see their convection: the mantle particles in bands of their
initial depth (100 km), the plume in red and the lid in blue.

    python annulus_video.py RUN OUT.mp4 [--fps 15] [--jobs 8]

RUN has jll/ (the Julia: viscosity.zarr and particles_trajectories.zarr) and cppa/ (the C++ with the annulus, which
writes only ASCII: viscosity_<step>.txt, time_<step>.txt and step_<step>_<rank>.txt, one particle per element, as
the trajectories of the Julia; its ids are numbered per rank). The initial depth of each id, which sets its band,
comes from the first output of each code; the particles the C++ adds later have no band (the light grey). Each frame is an output of the Julia and the output of the C++ nearest in time.
The two codes write x as the arc length at the outer radius and z = r - outer radius; the plot uses
X = r sin(theta), Z = r cos(theta), theta = (x - lx/2)/outer radius (attributes of the zarr stores).
Needs numpy, matplotlib, xarray, zarr and ffmpeg (conda environment tapioca).
"""
import argparse
import re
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


def ascii_vector(path):
    """Values of a PETSc Vec written in ASCII (all the processes, natural order)."""
    with open(path) as f:
        return np.array([float(s) for s in f if s and s[0] in "+-0123456789."])


def cpp_outputs(folder):
    steps = sorted(int(m.group(1)) for p in folder.glob("time_*.txt") if (m := re.match(r"time_(\d+)\.txt", p.name)))
    times = np.array([float(open(folder / f"time_{s}.txt").readline().split()[-1]) / 1e6 for s in steps])
    return np.array(steps), times


def cpp_particles(folder, step):
    data = [np.loadtxt(p, ndmin=2) for p in folder.glob(f"step_{step}_*.txt")]
    data = np.vstack([d for d in data if d.size])
    return data[:, 0], data[:, 1], data[:, 2].astype(int), data[:, 3].astype(int)


def depth_table(ids, z):
    """Initial depth of each id: (sorted ids, depths)."""
    o = np.argsort(ids)
    return ids[o], -z[o]


def colors(ids, layers, table):
    """Colour of each particle: plume, lid, or the band of its initial depth (mantle)."""
    ids0, depth0 = table
    i = np.clip(np.searchsorted(ids0, ids), 0, len(ids0) - 1)
    depth = np.where(ids0[i] == ids, depth0[i], 0.0)               # no initial depth: band0
    band = np.floor(depth / BAND).astype(int) % 2
    c = np.where(band == 0, COLORS["band0"], COLORS["band1"]).astype(object)
    c[layers == 1] = COLORS["plume"]
    c[layers == 3] = COLORS["lid"]
    return c


def physical(x, z, R, lx):
    theta = (x - lx / 2) / R
    r = R + z
    return r * np.sin(theta) / 1e3, (r * np.cos(theta) - R) / 1e3


def frame(args):
    k, run, out, R, lx, xg, zg, (jtab, ctab), (jt, jstep, ci, cstep, ctime) = args
    V = xr.open_zarr(run / "jll" / "viscosity.zarr").viscosity.isel(time=k).values
    p = xr.open_zarr(run / "jll" / "particles_trajectories.zarr").isel(time=k)
    jx, jz, jl, jid = p.x.values, p.z.values, p.lithology.values, p.id.values
    ok = jl >= 0                                                    # removed particles: -1
    Vc = ascii_vector(run / "cppa" / f"viscosity_{cstep}.txt").reshape(len(zg), len(xg))
    cx, cz, cid, cl = cpp_particles(run / "cppa", cstep)
    Xg, Zg = physical(*np.meshgrid(xg, zg), R, lx)
    fig, axes = plt.subplots(2, 2, figsize=(16, 7.2), constrained_layout=True)
    for col, (name, visc, px, pz, pid, pl, tab, t, s) in enumerate(
            [("C++ (mandyoc_jpm, spherical_shell)", Vc, cx, cz, cid, cl, ctab, ctime, cstep),
             ("Julia (mandyocjll)", V, jx[ok], jz[ok], jid[ok], jl[ok], jtab, jt, jstep)]):
        ax = axes[0, col]
        im = ax.pcolormesh(Xg, Zg, np.log10(np.where(visc > 0, visc, np.nan)), cmap="viridis", vmin=18, vmax=23, shading="gouraud", rasterized=True)
        ax.set_title(f"{name}: {t:.2f} Myr (passo {s})")
        ax = axes[1, col]
        keep = pl != 4                                              # no air
        X, Z = physical(px[keep], pz[keep], R, lx)
        ax.scatter(X, Z, c=colors(pid[keep], pl[keep], tab), s=1.2, linewidths=0, rasterized=True)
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
    ds = xr.open_zarr(a.run / "jll" / "viscosity.zarr")
    p0 = xr.open_zarr(a.run / "jll" / "particles_trajectories.zarr").isel(time=0)
    jtab = depth_table(p0.id.values, p0.z.values)
    R, lx = ds.attrs["outer_radius"], ds.attrs["lx"]
    jtimes, jsteps = ds.time.values.astype(float), ds.step.values
    csteps, ctimes = cpp_outputs(a.run / "cppa")
    _, cz0, cid0, _ = cpp_particles(a.run / "cppa", csteps[0])
    ctab = depth_table(cid0, cz0)
    pairs = []
    for t, s in zip(jtimes, jsteps):
        i = int(np.argmin(abs(ctimes - t)))
        pairs.append((t, int(s), i, int(csteps[i]), ctimes[i]))
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        args = [(k, a.run, tmp, R, lx, ds.x.values, ds.z.values, (jtab, ctab), pr) for k, pr in enumerate(pairs)]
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
