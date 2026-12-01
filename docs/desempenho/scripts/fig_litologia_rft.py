"""Lithology of the rft_sed_melt scenario in Mandyoc (C++) and mandyocjll (Julia) at 0, 6.48, 13.48 and 19.98 Myr, in
the style of the videos of post_processing (estilo.py).

    python fig_litologia_rft.py DATA OUT

DATA has rft_sed_melt_cpp and rft_sed_melt_jll with lithology.nc, strain.nc, temperature.nc and infos_*.txt (the
scenario folders on Hypatia, or only these times of them); writes OUT/litologia_cpp.png and OUT/litologia_julia.png.
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import xarray as xr

sys.path.insert(0, str(Path(__file__).resolve().parent))
import estilo as es

data, out = Path(sys.argv[1]), Path(sys.argv[2])
out.mkdir(parents=True, exist_ok=True)
TIMES = [0, 6.48, 13.48, 19.98]


def field(case, name, t):
    """(x, z, values (z, x)) at the output nearest to t Myr, with x and z in m and increasing."""
    d = xr.open_dataset(data / case / f"{name}.nc")
    v = d[name].isel(time=int(np.argmin(np.abs(d.time.values - t)))).sortby("z").sortby("x")
    return v.x.values, v.z.values, v.values, float(v.time)


for case, name in (("rft_sed_melt_cpp", "litologia_cpp"), ("rft_sed_melt_jll", "litologia_julia")):
    layers = es.layers_from_infos(next((data / case).glob("infos_*.txt")))
    colors = es.colors_of(layers)
    fig, axes = plt.subplots(len(TIMES), 1, figsize=(12, 3.0 * len(TIMES) + 1.3), sharex=True, layout="constrained")
    for k, (ax, t) in enumerate(zip(axes, TIMES)):
        x, z, lit, tt = field(case, "lithology", t)
        es.plot_lithology(ax, (x, z, lit.astype(int), colors), field(case, "strain", t)[:3], field(case, "temperature", t)[:3],
                          label_x=[450, 300, 900] if k == 0 else None)
        ax.set_xlim(0, 1200); ax.set_ylim(-360, 40); ax.set_ylabel("Depth [km]")
        ax.set_title(f"{'abcd'[k]}) Time = {tt:.2f} Myr", loc="left", fontsize=11)
    axes[-1].set_xlabel("Distance [km]")
    es.strain_bar(axes[-1], position=(0.02, 0.08))
    es.layers_legend(fig, es.layer_handles(layers))
    fig.savefig(out / f"{name}.png", dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(name, "ok")
