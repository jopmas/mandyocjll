"""The solutions of the v3 campaign, read from the zarr stores where they ran (Hypatia), in a small JSON that
analyze_v3.py and the figures of desempenho_cpp_julia_v2.md use:

    python fields_v3.py V3 OUT.json      # V3: /scratch/jpmacedo/mandyocjll_tests/v3

- "compare": C++ x Julia (and SI x non-dimensional) of the pairs of runs with the same physics, by compare_runs.py;
- "uplift": the uplift of the Crameri case 2 runs: highest point of the surface minus its initial height, at each
  output (the C++ of ggciag main writes ASCII: surface_N.txt and the times of the "step = " lines of FD.out);
- "vrms": the root mean square velocity of the van Keken runs (trapezoidal mean over the nodes), in m/s;
- "surface": profiles of the surface (every 10th node) of the rifts with and without the weak seed.
Runs that are missing are skipped; runs that are still running (their job in RUNNING) are skipped with --skip.
"""
import json
import re
import sys
from pathlib import Path

import numpy as np
import xarray as xr

sys.path.insert(0, str(Path(__file__).parent))
from compare_runs import compare

V3, OUT = Path(sys.argv[1]), Path(sys.argv[2])
SKIP = sys.argv[sys.argv.index("--skip") + 1].split(",") if "--skip" in sys.argv else []

PAIRS = {
    "completa": ("completa/cpp", "completa/jll"),
    "seed_completa": ("seed/completa/cpp", "seed/completa/jll"),
    "seed_valid": ("seed/valid/cpp", "seed/valid/jll"),
    "crameri": ("crameri/cpp", "crameri/jll"),
    "b2_crameri": ("b2/crameri/cpp", "b2/crameri/jll"),
    "b2_crameri_annulus": ("b2/crameri_annulus/cppa", "b2/crameri_annulus/jll"),
    "vk2d": ("b2/vk2d/cpp", "b2/vk2d/jll"),
    "vk3d_q2d": ("b2/vk3d_q2d/cpp", "b2/vk3d_q2d/jll"),
    "vk3d": ("b2/vk3d/cpp", "b2/vk3d/jll"),
    "rk4_direct": ("rk4/direct/cpp", "rk4/direct/jll"),
    "rk4_bjacobi": ("rk4/bjacobi/cpp", "rk4/bjacobi/jll"),
}
for dim in ("2d", "3d"):
    PAIRS[f"unidades_{dim}_SI"] = (f"unidades/{dim}/cpp_ndFalse", f"unidades/{dim}/jll_ndFalse")
    PAIRS[f"unidades_{dim}_nd"] = (f"unidades/{dim}/cpp_ndTrue", f"unidades/{dim}/jll_ndTrue")
    PAIRS[f"unidades_{dim}_cpp"] = (f"unidades/{dim}/cpp_ndTrue", f"unidades/{dim}/cpp_ndFalse")
    PAIRS[f"unidades_{dim}_jll"] = (f"unidades/{dim}/jll_ndTrue", f"unidades/{dim}/jll_ndFalse")

UPLIFT = ["crameri/cpp", "crameri/jll", "crameri/jll_fssa_legacy", "crameri/cpp_old", "b2/crameri/cpp",
          "b2/crameri/jll", "b2/crameri_annulus/cppa", "b2/crameri_annulus/jll", "b2/malhas/crameri",
          "b2/malhas/crameri_refined", "b2/malhas/crameri_fine"]
VRMS = ["b2/vk2d/cpp", "b2/vk2d/jll", "b2/vk3d_q2d/cpp", "b2/vk3d_q2d/jll", "b2/vk3d/cpp", "b2/vk3d/jll"]
SURFACE = ["completa/cpp", "completa/jll", "seed/completa/cpp", "seed/completa/jll", "seed/rs/coarse",
           "seed/rs/refined", "seed/rs/fine", "seed/rs/none", "seed/rs/theunissen", "seed/rs/fastscape"]


def has(run, store):
    if run in SKIP:
        return False
    return (V3 / run / f"{store}.zarr" / ".zgroup").exists() or (V3 / run / f"{store}.zarr" / "zarr.json").exists()


def uplift(run):
    folder = V3 / run
    if has(run, "surface"):
        s = xr.open_zarr(folder / "surface.zarr")
        z = s.surface.values
        return {"t_myr": s.time.values.astype(float).tolist(), "uplift_m": (z.max(axis=1) - z[0].max()).tolist(),
                "steps": s.step.values.astype(int).tolist()}
    times = {int(m.group(1)): float(m.group(2)) / 1e6 for m in
             re.finditer(r"^step = (\d+), time = ([0-9.eE+-]+) yr", (folder / "FD.out").read_text(errors="replace"), re.M)}
    times[0] = 0.0
    files = sorted(folder.glob("surface_*.txt"), key=lambda p: int(p.stem.split("_")[1]))
    if not files:
        return None
    z0 = np.loadtxt(files[0])[:, 1].max()
    steps = [int(p.stem.split("_")[1]) for p in files if int(p.stem.split("_")[1]) in times]
    up = [float(np.loadtxt(folder / f"surface_{k}.txt")[:, 1].max() - z0) for k in steps]
    return {"t_myr": [times[k] for k in steps], "uplift_m": up, "steps": steps}


def trapz_weights(n):
    w = np.ones(n); w[0] = w[-1] = 0.5
    return w / w.sum()


def vrms(run):
    v = xr.open_zarr(V3 / run / "velocity.zarr")
    comps = [c for c in ("vx", "vy", "vz") if c in v]
    w = 1.0
    for dim in v.vx.dims[1:]:
        shape = [1] * (v.vx.ndim - 1); shape[v.vx.dims[1:].index(dim)] = v.sizes[dim]
        w = w * trapz_weights(v.sizes[dim]).reshape(shape)
    out = []
    for i in range(v.sizes["time"]):
        sq = sum(np.asarray(v[c].isel(time=i).values, dtype=float) ** 2 for c in comps)
        out.append(float(np.sqrt((sq * w).sum())))
    return {"t_myr": v.time.values.astype(float).tolist(), "vrms": out, "steps": v.step.values.astype(int).tolist(),
            "units": v.vx.attrs.get("units", "")}


def surfaces(run):
    s = xr.open_zarr(V3 / run / "surface.zarr")
    return {"x_km": (s.x.values[::10] / 1e3).tolist(), "t_myr": s.time.values.astype(float).tolist(),
            "surface_m": s.surface.values[:, ::10].round(1).tolist()}


res = {"compare": {}, "uplift": {}, "vrms": {}, "surface": {}}
for name, (a, b) in PAIRS.items():
    if has(a, "velocity") and has(b, "velocity"):
        print("compare", name, flush=True)
        res["compare"][name] = compare(V3 / a, V3 / b)
for run in UPLIFT:
    if (V3 / run).exists() and run not in SKIP:
        print("uplift", run, flush=True)
        u = uplift(run)
        if u:
            res["uplift"][run] = u
for run in VRMS:
    if has(run, "velocity"):
        print("vrms", run, flush=True)
        res["vrms"][run] = vrms(run)
for run in SURFACE:
    if has(run, "surface"):
        print("surface", run, flush=True)
        res["surface"][run] = surfaces(run)
OUT.write_text(json.dumps(res))
print(OUT)
