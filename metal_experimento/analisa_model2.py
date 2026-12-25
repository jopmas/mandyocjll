"""Resumo das rodadas do model2 (run_model2.sh): tempo total, tempo dos estágios do -log_view, iterações não lineares
e a diferença dos campos na última saída em relação à rodada de referência (GAMG, 10 processos).

    python analisa_model2.py PASTA_DAS_RODADAS
"""
import re
import sys
from pathlib import Path

import numpy as np
import xarray as xr

runs = Path(sys.argv[1])
names = ["gamg_np10", "gamg_np1", "metal_np10", "metal_np1"]
ref = "gamg_np10"


def stages(log):
    out = {}
    m = re.search(r"Summary of Stages:.*?\n(.*?)\n\n", log, re.S)
    for line in m.group(1).splitlines()[1:] if m else []:
        g = re.match(r"^\s*\d+:\s+(.+?):\s+([0-9.eE+-]+)", line)
        if g:
            out[g.group(1)] = float(g.group(2))
    return out


def last(store, var):
    ds = xr.open_zarr(store)
    return np.asarray(ds[var].isel(time=-1).values, dtype=float), int(ds.step.values[-1])


rows = []
for n in names:
    d = runs / f"model2_{n}"
    log = (d / "run.log").read_text(errors="replace")
    total = float(re.search(r"tempo total ([0-9.]+) s", log).group(1))
    st = stages(log)
    nl = sum(int(x) for x in re.findall(r"(\d+) nonlinear iterations", log))
    vcyc = re.search(r"metal_mg: (\d+) aplica", log)
    rows.append((n, total, st.get("Uzawa", np.nan) + st.get("SetupPC", np.nan), nl, int(vcyc.group(1)) if vcyc else None))

print("| rodada | tempo total (s) | Uzawa + SetupPC (s) | iterações não lineares | V-ciclos |")
print("|---|---:|---:|---:|---:|")
for n, t, u, nl, v in rows:
    print(f"| {n} | {t:.1f} | {u:.1f} | {nl} | {v if v is not None else ''} |")

print()
print(f"Diferença na última saída em relação a {ref} (norma L2 relativa):")
for var, store in (("vx", "velocity"), ("vz", "velocity"), ("viscosity", "viscosity"), ("pressure", "pressure")):
    try:
        a, step = last(runs / f"model2_{ref}" / f"{store}.zarr", var)
    except Exception as e:  # noqa: BLE001
        print(var, "não encontrado:", e)
        continue
    line = [f"{var} (passo {step}):"]
    for n in names:
        if n == ref:
            continue
        b, _ = last(runs / f"model2_{n}" / f"{store}.zarr", var)
        if var == "viscosity":
            ok = (a > 0) & (b > 0)
            la, lb = np.log10(a[ok]), np.log10(b[ok])
            line.append(f"{n} {np.abs(lb - la).max():.1e} (máx. em log10, {(~ok).sum()} nós sem valor)")
        else:
            line.append(f"{n} {np.linalg.norm(b - a) / np.linalg.norm(a):.1e}")
    print("  ".join(line))
