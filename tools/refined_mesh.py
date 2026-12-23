"""Refined meshes for mandyocjll (mesh_from_ascii = True): nodes from refined zones, and the inputs of a scenario on them.

    python tools/refined_mesh.py FOLDER OUT --x 450e3 750e3 500 --z -150e3 0 500 [--ratio 1.1]

reads the scenario of FOLDER (param.txt, interfaces.txt, input_temperature_0.txt, input_velocity_0.txt, on a uniform
mesh), builds a mesh with element size dx inside each --x zone (x1 x2 dx, m; may be repeated) and dz inside each --z
zone (z1 z2 dz, z from -lz to 0), and the spacing of the uniform mesh of FOLDER elsewhere, growing by --ratio from
one element to the next in between; writes to OUT the scenario on that mesh (nx and nz changed, mesh_from_ascii =
True, x_nodes.txt and z_nodes.txt) with the interfaces, the temperature and the velocity interpolated linearly. In a
closed box, the vertical velocity of the top is corrected by a constant so that the net volume flux is zero. The
other files of FOLDER are copied. 2D only.

As a module: nodes(a, b, h_coarse, zones, ratio) gives the coordinates.
"""
import argparse
import re
import shutil
from pathlib import Path

import numpy as np


def nodes(a, b, h_coarse, zones, ratio=1.1):
    """Nodes from a to b: spacing h inside each zone (z1, z2, h), growing by `ratio` per element away from it, up to
    h_coarse. The number of elements is the integral of 1/spacing, rounded."""
    def h(x):
        out = np.full_like(x, h_coarse, dtype=float)
        for z1, z2, hz in zones:
            out = np.minimum(out, hz + (ratio - 1) * np.maximum(np.maximum(z1 - x, x - z2), 0.0))
        return out
    xs = np.linspace(a, b, 400_001)
    F = np.concatenate([[0.0], np.cumsum(0.5 * (1 / h(xs[1:]) + 1 / h(xs[:-1])) * np.diff(xs))])
    n = max(int(round(F[-1])), 1)
    out = np.interp(np.linspace(0, F[-1], n + 1), F, xs)
    out[0], out[-1] = a, b
    return out


def read_param(path):
    return {m.group(1): m.group(2) for m in re.finditer(r"(?m)^\s*(\w+)\s*=\s*([^#\s]+)", path.read_text())}


def set_param(text, key, value):
    pattern = rf"(?m)^(\s*{key}\s*=\s*)[^#\n]*"
    return re.sub(pattern, rf"\g<1>{value} ", text) if re.search(pattern, text) else text + f"\n{key} = {value}\n"


def closed_box(param):
    """Box with the normal velocity fixed on its whole boundary: what goes in has to come out."""
    def on(key, default):                # the same values as in src/reader.jl
        return param.get(key, default).lower() in ("true", "on", "fixed")
    walls = ["top", "bot"] + ([] if on("periodic_boundary", "false") else ["left", "right"])
    return param.get("geometry", "cartesian").lower() != "annulus" and not on("winkler_foundation", "false") and \
        all(on(f"{wall}_normal_velocity", "fixed") for wall in walls)


def balance_volume(V, x, z):
    """The interpolated velocity V [nz, nx, 2] does not conserve volume exactly, and then the pressure iterations of a closed
    box do not converge: adds a constant to the vertical velocity of the top, in place, so that the net flux is zero."""
    def integral(v, s):                  # exact for the linear elements
        return np.sum((v[1:] + v[:-1]) / 2 * np.diff(s))
    flux = np.array([integral(V[:, -1, 0], z), -integral(V[:, 0, 0], z), integral(V[-1, :, 1], x), -integral(V[0, :, 1], x)])
    inflow = sum(integral(np.abs(v), s) for v, s in ((V[:, -1, 0], z), (V[:, 0, 0], z), (V[-1, :, 1], x), (V[0, :, 1], x))) / 2
    correction = -flux.sum() / (x[-1] - x[0])
    V[-1, :, 1] += correction
    if inflow > 0:
        print(f"net volume flux of the interpolated velocity: {flux.sum() / inflow:.1e} of the inflow; "
              f"removed by adding {correction:.2e} m/s to the vertical velocity of the top")


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("folder"); p.add_argument("out")
    p.add_argument("--x", nargs=3, type=float, action="append", default=[], metavar=("X1", "X2", "DX"))
    p.add_argument("--z", nargs=3, type=float, action="append", default=[], metavar=("Z1", "Z2", "DZ"))
    p.add_argument("--ratio", type=float, default=1.1)
    a = p.parse_args()
    src, out = Path(a.folder), Path(a.out)
    param = read_param(src / "param.txt")
    nx, nz, lx, lz = int(param["nx"]), int(param["nz"]), float(param["lx"]), float(param["lz"])
    x0, z0 = np.linspace(0, lx, nx), np.linspace(-lz, 0, nz)
    xn = nodes(0.0, lx, lx / (nx - 1), a.x, a.ratio) if a.x else x0
    zn = nodes(-lz, 0.0, lz / (nz - 1), a.z, a.ratio) if a.z else z0
    out.mkdir(parents=True, exist_ok=True)
    for f in src.iterdir():
        if f.is_file() and f.name not in ("param.txt", "interfaces.txt", "input_temperature_0.txt", "input_velocity_0.txt"):
            shutil.copy(f, out / f.name)
    text = (src / "param.txt").read_text()
    text = set_param(set_param(set_param(text, "nx", len(xn)), "nz", len(zn)), "mesh_from_ascii", "True")
    (out / "param.txt").write_text(text)
    np.savetxt(out / "x_nodes.txt", xn, fmt="%.6f"); np.savetxt(out / "z_nodes.txt", zn, fmt="%.6f")
    # interfaces: property lines, then one line per node in x with the depth of each interface
    lines = (src / "interfaces.txt").read_text().splitlines()
    head = [l for l in lines if l.split() and not re.match(r"^[-+\d.]", l.split()[0])]
    depths = np.array([[float(v) for v in l.split()] for l in lines if l.split() and re.match(r"^[-+\d.]", l.split()[0])])
    new = np.column_stack([np.interp(xn, x0, depths[:, q]) for q in range(depths.shape[1])])
    (out / "interfaces.txt").write_text("\n".join(head) + "\n" + "\n".join(" ".join(f"{v:.1f}" for v in r) for r in new) + "\n")
    # nodal fields: x fastest, then z from the bottom
    def regrid(field):                   # field [nz, nx] -> [len(zn), len(xn)], bilinear
        rows = np.array([np.interp(xn, x0, field[k]) for k in range(nz)])
        return np.array([np.interp(zn, z0, rows[:, i]) for i in range(len(xn))]).T
    if (src / "input_temperature_0.txt").exists():
        T = np.loadtxt(src / "input_temperature_0.txt").reshape(nz, nx)
        np.savetxt(out / "input_temperature_0.txt", regrid(T).ravel(), header="T1\nT2\nT3\nT4")
    if (src / "input_velocity_0.txt").exists():
        V = np.loadtxt(src / "input_velocity_0.txt").reshape(nz, nx, 2)
        Vn = np.stack([regrid(V[..., c]) for c in range(2)], axis=-1)
        if closed_box(param):
            balance_volume(Vn, xn, zn)
        np.savetxt(out / "input_velocity_0.txt", Vn.ravel(), header="v1\nv2\nv3\nv4")
    print(f"{len(xn)} x {len(zn)} nodes (uniform: {nx} x {nz}); smallest element {np.diff(xn).min():.0f} x {np.diff(zn).min():.0f} m")


if __name__ == "__main__":
    main()
