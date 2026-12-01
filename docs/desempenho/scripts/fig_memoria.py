"""Memory of rft_sed_melt (48 processes, 400 steps) with and without --heap-size-hint, and of the C++ code, from the
samples of sample_memory.sh (data/memoria/CASE.csv, MiB, every 30 s).

    python fig_memoria.py DATA OUT

Only the samples with the 48 processes of the job are used: two of the jobs shared a node, and the sampler also counted
the processes of the other job with the same name (96 processes, or 88 for the C++).
"""
import csv
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

data, out = Path(sys.argv[1]), Path(sys.argv[2])
GB = 1024 * 1024 / 1e9              # MiB to GB (10^9 bytes, as the GB of the Slurm MaxRSS in the text)
cases = {"jll": "Julia", "jll_1G": "Julia, --heap-size-hint=1G", "jll_300M": "Julia, --heap-size-hint=300M", "cpp": "C++"}
colors = {"jll": "#2b6cb0", "jll_1G": "#38a169", "jll_300M": "#d69e2e", "cpp": "0.3"}
res, fig = {}, plt.figure(figsize=(12, 3.8), layout="constrained")
ax = fig.subplots(1, 2)
for c, label in cases.items():
    rows = [{k: float(v) for k, v in r.items()} for r in csv.DictReader(open(data / f"{c}.csv"))]
    own = [r for r in rows if r["processes"] == 48]
    steady = [r for r in own if r["step"] >= 50] if c != "cpp" else own     # the C++ log has no "step N:" lines
    mean = lambda k: sum(r[k] for r in steady) / len(steady) * GB
    res[c] = {k: round(mean(k), 2) for k in ("rss_sum", "pss_sum", "anon_sum")}
    res[c]["anon_max_process"] = round(max(r["anon_max"] for r in own) * GB, 3)
    if c != "cpp":
        ax[0].plot([r["step"] for r in own], [r["anon_sum"] * GB for r in own], ".", ms=3, color=colors[c], label=label)
    else:
        ax[0].axhline(res[c]["anon_sum"], color=colors[c], ls="--", label=f"{label} (média)")
x = range(len(cases))
for k, (key, name) in enumerate((("rss_sum", "RSS"), ("pss_sum", "PSS"), ("anon_sum", "anônima"))):
    ax[1].bar([i + (k - 1) * 0.27 for i in x], [res[c][key] for c in cases], 0.25, label=name,
              color=("#a0aec0", "#4a5568", "#c05621")[k])
ax[1].set_xticks(list(x), ["Julia", "Julia\n1G", "Julia\n300M", "C++"])
ax[0].set_xlabel("passo"); ax[0].set_ylabel("memória anônima, soma (GB)"); ax[0].set_ylim(0, None)
ax[0].set_title("a) memória própria dos 48 processos", loc="left"); ax[0].legend(frameon=False, fontsize=8)
ax[1].set_ylabel("soma dos 48 processos (GB)"); ax[1].set_title("b) média depois do passo 50", loc="left")
ax[1].legend(frameon=False, fontsize=8)
for a in ax: a.grid(alpha=0.3)
fig.savefig(out / "memoria_heap_hint.png", dpi=150)
json.dump(res, open(data / "resumo.json", "w"), indent=1)
print(json.dumps(res, indent=1))
