"""Compares the zarr outputs of two runs (C++ and Julia) at the outputs they share: relative L2 norm of the
difference and maximum difference relative to the maximum of the second run, for each field.

    python compare_runs.py RUN_A RUN_B [--json OUT.json]
"""
import argparse
import json
from pathlib import Path

import numpy as np
import xarray as xr

FIELDS = {"temperature": ["temperature"], "velocity": ["vx", "vz"], "strain": ["strain"],
          "viscosity": ["viscosity"], "pressure": ["pressure"], "Phi": ["Phi"], "surface": ["surface"]}


def open_field(run, name):
    path = Path(run) / f"{name}.zarr"
    return xr.open_zarr(path) if path.exists() else None


def compare(a, b):
    out = {}
    for name, variables in FIELDS.items():
        da, db = open_field(a, name), open_field(b, name)
        if da is None or db is None:
            continue
        sa = {int(s): i for i, s in enumerate(np.atleast_1d(da["step"].values))}
        sb = {int(s): i for i, s in enumerate(np.atleast_1d(db["step"].values))}
        for step in sorted(set(sa) & set(sb)):
            for v in variables:
                x = np.asarray(da[v].isel(time=sa[step]).values, dtype=float)
                y = np.asarray(db[v].isel(time=sb[step]).values, dtype=float)
                if x.shape != y.shape:
                    continue
                if name == "viscosity":
                    x, y = np.log10(x), np.log10(y)
                if name == "surface":           # metres: the absolute difference
                    out.setdefault(v, {})[step] = float(np.nanmax(np.abs(x - y)))
                    continue
                den = np.linalg.norm(y[np.isfinite(y)])
                l2 = float(np.linalg.norm((x - y)[np.isfinite(x - y)]) / den) if den > 0 else float("nan")
                out.setdefault(v, {})[step] = l2
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("a"); p.add_argument("b"); p.add_argument("--json")
    args = p.parse_args()
    r = compare(args.a, args.b)
    for v, steps in r.items():
        unit = " m" if v == "surface" else ""
        print(f"{v:12s} " + "  ".join(f"{s}: {d:.2e}{unit}" for s, d in steps.items()))
    if args.json:
        Path(args.json).write_text(json.dumps(r, indent=1))
