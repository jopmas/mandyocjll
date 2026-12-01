"""Field differences of the v2 runs: nondimensionalization True x False (Julia and C++) and Julia x C++ (model2 3D).

    python compara_unidades.py DATA OUT.json

DATA has units_2d/, units_3d/ and t4b_m2_rk4_* (zarr of mandyocjll, text files of the C++ code). The C++ code with
nondimensionalization = True writes the velocity in units of veloc0 = rho g h0^2 / visc_max (temperature in C).
"""
import json
import sys
from pathlib import Path

import numpy as np
import zarr

data = Path(sys.argv[1])
VELOC0 = {"2d": 3300 * 10 * 300e3**2 / 1e25, "3d": 3300 * 10 * 300e3**2 / 1e24}
SHAPE = {"2d": (76, 351), "3d": (41, 9, 201)}
STEP = {"2d": 450, "3d": 30}


def cpp(folder, name, dim, scale=1.0):
    v = np.array([float(l) for l in open(folder / f"{name}_{STEP[dim]}.txt") if l.strip() and l.strip()[0] in "-0123456789"])
    dof = v.size // np.prod(SHAPE[dim])
    v = v.reshape(*SHAPE[dim], dof) if dof > 1 else v.reshape(SHAPE[dim])
    return v * scale


def jll(folder, name, dim):
    g = zarr.open(folder / f"{name}.zarr", mode="r")
    i = list(g["step"][:]).index(STEP[dim])
    if name == "velocity":
        comps = ("vx", "vz") if dim == "2d" else ("vx", "vy", "vz")
        return np.stack([np.asarray(g[c][i], float) for c in comps], -1)
    return np.asarray(g[name][i], float)


def fields(folder, dim):
    if (folder / "velocity.zarr").exists():
        return {n: jll(folder, n, dim) for n in ("temperature", "velocity", "strain")}
    nd = "nd" in folder.name
    return {"temperature": cpp(folder, "temperature", dim), "strain": cpp(folder, "strain", dim),
            "velocity": cpp(folder, "velocity", dim, VELOC0[dim] if nd else 1.0)}


def rel(a, b):
    return float(np.linalg.norm(a - b) / np.linalg.norm(b))


def compare(a, b):
    A, B = fields(a[0], a[1]), fields(b[0], b[1])
    return {"T": rel(A["temperature"], B["temperature"]), "v": rel(A["velocity"], B["velocity"]),
            "strain": rel(A["strain"], B["strain"])}


pairs = {
    "2D Julia: adimensional x SI": ((data / "units_2d/jll_nd", "2d"), (data / "units_2d/jll_SI", "2d")),
    "2D C++: adimensional x SI": ((data / "units_2d/cpp_nd", "2d"), (data / "units_2d/cpp_SI", "2d")),
    "2D Julia x C++ (SI)": ((data / "units_2d/jll_SI", "2d"), (data / "units_2d/cpp_SI", "2d")),
    "3D Julia: adimensional x SI": ((data / "units_3d/jll_nd", "3d"), (data / "units_3d/jll_SI", "3d")),
    "3D C++: adimensional x SI": ((data / "units_3d/cpp_nd", "3d"), (data / "units_3d/cpp_SI", "3d")),
    "3D Julia x C++ (SI, iterativo)": ((data / "t4b_m2_rk4_jll", "3d"), (data / "t4b_m2_rk4_cpp", "3d")),
    "3D Julia x C++ (SI, MUMPS)": ((data / "t4b_m2_rk4_jll_direct", "3d"), (data / "t4b_m2_rk4_cpp_direct", "3d")),
    "3D Julia: iterativo x MUMPS": ((data / "t4b_m2_rk4_jll", "3d"), (data / "t4b_m2_rk4_jll_direct", "3d")),
    "3D C++: iterativo x MUMPS": ((data / "t4b_m2_rk4_cpp", "3d"), (data / "t4b_m2_rk4_cpp_direct", "3d")),
}
res = {}
for name, (a, b) in pairs.items():
    res[name] = compare(a, b)
    print(f"{name:34s} T {res[name]['T']:.2e}  |v| {res[name]['v']:.2e}  strain {res[name]['strain']:.2e}")
json.dump(res, open(sys.argv[2], "w"), indent=1)
