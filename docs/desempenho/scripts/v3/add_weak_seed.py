"""Copies the input files of a rift scenario and adds the weak seed of the tapIOca rifts (rft_jll_Clc100_Uc20Lc15):
a block above the Moho at the centre of the domain, in the lower crust, with the rheology of the lower crust,
C = 0.1 and weakening_seed = 1.0 (the particles in it start with strain 1).

    python add_weak_seed.py SRC DST [--width 6e3] [--height 6e3] [--moho 1] [--x0 LX/2]

The seed is a new layer right above the interface --moho (the top of the lithospheric mantle): a new interface,
equal to the Moho except within |x - x0| <= width/2, where it is height above it (and never above the next
interface). The layers above it move up by one: their property columns, magmatic_layer in param.txt (and n_interfaces grows
by one) and the
layers of sediment_layers.txt. The x of the interfaces are the nodes of the mesh: x_nodes.txt if the mesh is
refined, else nx nodes from 0 to lx.
"""
import argparse
import re
import shutil
from pathlib import Path

import numpy as np

FILES = ("param.txt", "interfaces.txt", "sedimentation_rate.txt", "sediment_layers.txt", "base_level.txt",
         "x_nodes.txt", "z_nodes.txt", "vel_bc.txt", "velz_bc.txt")


def param(path, key):
    m = re.search(rf"^{key}\s*=\s*([^#\s]+)", path.read_text(), re.M)
    return m.group(1) if m else None


def set_param(path, key, value):
    text = path.read_text()
    text, n = re.subn(rf"^({key}\s*=\s*)[^#\s]+", rf"\g<1>{value}", text, flags=re.M)
    assert n == 1, key
    path.write_text(text)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("src"); p.add_argument("dst")
    p.add_argument("--width", type=float, default=6e3); p.add_argument("--height", type=float, default=6e3)
    p.add_argument("--moho", type=int, default=1); p.add_argument("--x0", type=float)
    a = p.parse_args()
    src, dst = Path(a.src), Path(a.dst)
    dst.mkdir(parents=True, exist_ok=True)
    for f in src.glob("input_*_0.txt"):
        shutil.copy(f, dst)
    for f in FILES:
        if (src / f).exists():
            shutil.copy(src / f, dst)

    pf = dst / "param.txt"
    nx, lx = int(param(pf, "nx")), float(param(pf, "lx"))
    x = np.loadtxt(dst / "x_nodes.txt") if (dst / "x_nodes.txt").exists() else np.linspace(0, lx, nx)
    x0 = lx / 2 if a.x0 is None else a.x0

    lines = (dst / "interfaces.txt").read_text().splitlines()
    props = [ln.split() for ln in lines if ln.strip() and ln.split()[0][0].isalpha()]
    z = np.array([[float(v) for v in ln.split()] for ln in lines if ln.strip() and not ln.split()[0][0].isalpha()])
    assert z.shape[0] == len(x), (z.shape, len(x))
    m = a.moho
    seed = z[:, m].copy()
    inside = np.abs(x - x0) <= a.width / 2 + 1e-6
    assert inside.any(), "no node within the seed: make it wider"
    seed[inside] = np.minimum(z[inside, m] + a.height, z[inside, m + 1])
    z = np.insert(z, m + 1, seed, axis=1)

    out = []
    for row in props:                           # layer m+1 is the seed: a copy of the layer above the Moho
        name, vals = row[0], row[1:]
        new = {"C": "0.1", "weakening_seed": "1.0"}.get(name, vals[m + 1])
        vals = vals[:m + 1] + [new] + vals[m + 1:]
        out.append(f"{name:20s} " + " ".join(f"{v:15s}" for v in vals))
    out += [" ".join(f"{v:.1f}" for v in r) for r in z]
    (dst / "interfaces.txt").write_text("\n".join(out) + "\n")

    ni = param(pf, "n_interfaces")              # the C++ reads the number of interfaces from param.txt
    if ni is not None:
        set_param(pf, "n_interfaces", int(ni) + 1)
    ml = param(pf, "magmatic_layer")
    if ml is not None and int(ml) > m:
        set_param(pf, "magmatic_layer", int(ml) + 1)
    sl = dst / "sediment_layers.txt"
    if sl.exists():
        rows = [ln.split() for ln in sl.read_text().splitlines() if ln.strip()]
        sl.write_text("\n".join(f"{r[0]} {int(r[1]) + 1 if int(r[1]) > m else int(r[1])}" for r in rows) + "\n")
    print(f"{dst}: seed at x = {x[inside].min() / 1e3:.1f}-{x[inside].max() / 1e3:.1f} km ({inside.sum()} nodes), "
          f"z = {z[inside, m].max() / 1e3:.1f} to {seed[inside].max() / 1e3:.1f} km; {z.shape[1]} interfaces")


if __name__ == "__main__":
    main()
