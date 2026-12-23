"""Resamples a 2D Mandyoc scenario (param.txt, interfaces.txt, input_temperature_0.txt, input_velocity_0.txt) to
another mesh with the same domain: linear interpolation of the interfaces in x and bilinear interpolation of the
temperature and of the velocity. The other files of the folder are copied.

    python resample_rft.py SRC DST NX NZ
"""
import re
import shutil
import sys
from pathlib import Path

import numpy as np
from scipy.interpolate import RegularGridInterpolator


def key(text, name):
    return float(re.search(rf"^{name}\s*=\s*([^\s#]+)", text, re.M).group(1))


def read_field(path, ncomp, nx, nz):
    lines = path.read_text().splitlines()
    head = lines[:4]
    v = np.array([float(s) for s in lines[4:4 + ncomp * nx * nz]])
    return head, v.reshape(nz, nx, ncomp)                       # node(i, k) = k*Nx + i, components last


def write_field(path, head, f):
    with open(path, "w") as out:
        out.write("\n".join(head) + "\n")
        np.savetxt(out, f.reshape(-1), fmt="%.10g")


src, dst, NX, NZ = Path(sys.argv[1]), Path(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
dst.mkdir(parents=True, exist_ok=True)
for f in src.iterdir():
    if f.is_file():
        shutil.copy(f, dst / f.name)
param = (src / "param.txt").read_text()
nx, nz, lx, lz = int(key(param, "nx")), int(key(param, "nz")), key(param, "lx"), key(param, "lz")
x, z = np.linspace(0, lx, nx), np.linspace(-lz, 0, nz)
X, Z = np.linspace(0, lx, NX), np.linspace(-lz, 0, NZ)
param = re.sub(r"^(nx\s*=\s*)[^\s#]+", rf"\g<1>{NX}", param, flags=re.M)
param = re.sub(r"^(nz\s*=\s*)[^\s#]+", rf"\g<1>{NZ}", param, flags=re.M)
(dst / "param.txt").write_text(param)

lines = (src / "interfaces.txt").read_text().splitlines()
nhead = len(lines) - nx
values = np.array([[float(s) for s in l.split()] for l in lines[nhead:]])
new = np.column_stack([np.interp(X, x, values[:, j]) for j in range(values.shape[1])])
with open(dst / "interfaces.txt", "w") as out:
    out.write("\n".join(lines[:nhead]) + "\n")
    np.savetxt(out, new, fmt="%.6f")

ZZ, XX = np.meshgrid(Z, X, indexing="ij")
for name, ncomp in (("input_temperature_0.txt", 1), ("input_velocity_0.txt", 2)):
    head, f = read_field(src / name, ncomp, nx, nz)
    g = np.stack([RegularGridInterpolator((z, x), f[:, :, c])((ZZ, XX)) for c in range(ncomp)], axis=-1)
    write_field(dst / name, head, g)
print(f"{dst}: {NX} x {NZ}")
