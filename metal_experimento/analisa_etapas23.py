"""Tabela das rodadas de run_etapas23.sh: tempo total, tempo dos passos sem o passo 0 (que tem a compilação), estágios
do -log_view e iterações não lineares.  python analisa_etapas23.py PASTA_DAS_RODADAS [nomes...]"""
import re
import sys
from pathlib import Path

runs = Path(sys.argv[1])
names = sys.argv[2:] or ["e_gamg_np10", "e_gather_np10", "e_shm_np10", "e_part_np10", "e_shm_np4", "e_part_np4",
                         "e_shm_np1", "e_part_np1"]
cols = ["PartAtualiza", "PartMalha", "PartMove", "MontagemStokes", "SetupPC", "Uzawa", "Temperatura"]


def stages(log):
    out = {}
    m = re.search(r"Summary of Stages:.*?\n(.*?)\n\n", log, re.S)
    for line in m.group(1).splitlines()[1:] if m else []:
        g = re.match(r"^\s*\d+:\s+(.+?):\s+([0-9.eE+-]+)", line)
        if g:
            out[g.group(1)] = float(g.group(2))
    return out


print("| rodada | total (s) | passos 1–N (s) | it. não lineares | " + " | ".join(cols) + " |")
print("|---|" + "---:|" * (3 + len(cols)))
for n in names:
    f = runs / n / "run.log"
    if not f.exists():
        continue
    log = f.read_text(errors="replace")
    m = re.search(r"tempo total ([0-9.]+) s", log)
    if not m:
        print(f"| {n} | (não terminou) |"); continue
    steps = [float(x) for x in re.findall(r"^step [1-9]\d*:.*?, ([0-9.]+) s$", log, re.M)]
    nl = sum(int(x) for x in re.findall(r"(\d+) nonlinear iterations", log))
    st = stages(log)
    print(f"| {n} | {float(m.group(1)):.1f} | {sum(steps):.1f} | {nl} | " + " | ".join(f"{st.get(c, 0):.1f}" for c in cols) + " |")
