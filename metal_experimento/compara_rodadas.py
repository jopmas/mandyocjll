"""Diferença relativa (norma L2) dos campos na última saída comum de duas ou mais rodadas, em relação à primeira.

    python compara_rodadas.py REFERENCIA RODADA [RODADA ...]
"""
import sys
from pathlib import Path

import numpy as np
import xarray as xr

VARS = [("velocity", "vx"), ("velocity", "vz"), ("pressure", "pressure"), ("temperature", "temperature"),
        ("viscosity", "viscosity"), ("strain", "strain"), ("density", "density")]


def field(run, store, var, step):
    ds = xr.open_zarr(Path(run) / f"{store}.zarr")
    i = int(np.nonzero(ds.step.values == step)[0][0])
    return np.asarray(ds[var].isel(time=i).values, dtype=float)


ref, others = sys.argv[1], sys.argv[2:]
steps = set(xr.open_zarr(Path(ref) / "velocity.zarr").step.values)
for o in others:
    steps &= set(xr.open_zarr(Path(o) / "velocity.zarr").step.values)
step = max(steps)
print(f"passo {step}, diferença relativa para {Path(ref).name}:")
for o in others:
    out = []
    for store, var in VARS:
        try:
            a, b = field(ref, store, var, step), field(o, store, var, step)
        except (KeyError, FileNotFoundError, IndexError):
            continue
        ok = np.isfinite(a) & np.isfinite(b)
        if var == "viscosity":
            ok &= (a > 0) & (b > 0)
            a, b = np.log10(a[ok]), np.log10(b[ok])
        else:
            a, b = a[ok], b[ok]
        out.append(f"{var} {np.linalg.norm(b - a) / max(np.linalg.norm(a), 1e-300):.1e}")
    print(f"  {Path(o).name}: " + "  ".join(out))
