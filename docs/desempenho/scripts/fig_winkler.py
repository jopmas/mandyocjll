"""Relief over the crustal root of the Winkler test (C++, branch winkler of mandyoc_jpm): the series of the pgfplots
figure of winkler_doc/winkler_mandyoc.tex, copied to data/winkler/relevo_cpp.csv, and the figure.

    python fig_winkler.py TEX DATA OUT        reads the series from the .tex and writes DATA/relevo_cpp.csv and OUT
    python fig_winkler.py - DATA OUT          reads DATA/relevo_cpp.csv (without the .tex)
"""
import csv
import re
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

tex, data, out = sys.argv[1], Path(sys.argv[2]), Path(sys.argv[3])
NAMES = ["Winkler, Δρ = 10", "Winkler, Δρ = 10, Δt 4 vezes maior", "fundo fixo", "mola com ρ cheio (3300)"]
csv_path = data / "relevo_cpp.csv"
if tex != "-":
    text = Path(tex).read_text()
    series = [[tuple(map(float, l.split())) for l in block.strip().splitlines()]
              for block in re.findall(r"\\addplot\[(?!black,dashed)[^\]]*\] table \{(.*?)\}", text, re.S)]
    assert len(series) == len(NAMES), len(series)
    data.mkdir(parents=True, exist_ok=True)
    with open(csv_path, "w", newline="") as f:
        w = csv.writer(f); w.writerow(["caso", "tempo_myr", "relevo_km"])
        for name, s in zip(NAMES, series):
            w.writerows([name, t, h] for t, h in s)
rows = list(csv.DictReader(open(csv_path)))
style = {NAMES[0]: ("#2b6cb0", "-", 2.2), NAMES[1]: ("#2b6cb0", "--", 1.4), NAMES[2]: ("0.25", "-", 1.6),
         NAMES[3]: ("#d69e2e", "-", 1.6)}
fig, ax = plt.subplots(figsize=(8, 4.2), layout="constrained")
for name in NAMES:
    s = [(float(r["tempo_myr"]), float(r["relevo_km"])) for r in rows if r["caso"] == name]
    c, ls, lw = style[name]
    ax.plot(*zip(*s), color=c, ls=ls, lw=lw, label=name)
ax.axhline(4.545, color="0.5", ls=":", lw=1.2)
ax.text(0.995, 4.585, "Airy: 4,55 km", ha="right", va="bottom", fontsize=9, color="0.35")
ax.set_xlim(0, 1); ax.set_ylim(0, 5.4)
ax.set_xlabel("tempo (milhões de anos)"); ax.set_ylabel("relevo sobre a raiz (km)")
ax.grid(color="0.9"); ax.legend(loc="lower right", frameon=False, fontsize=9)
ax.xaxis.set_major_formatter(lambda v, _: f"{v:g}".replace(".", ","))
ax.yaxis.set_major_formatter(lambda v, _: f"{v:g}".replace(".", ","))
fig.savefig(out, dpi=150)
print("ok", out)
