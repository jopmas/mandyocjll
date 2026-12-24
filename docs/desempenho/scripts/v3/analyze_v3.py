"""Tables and figures of the v3 campaign (C++ x Julia with the same physics) of desempenho_cpp_julia_v2.md.

    python analyze_v3.py RUNS          # RUNS: a copy of /scratch/jpmacedo/mandyocjll_tests/v3 (timing.csv, FD.out,
                                       # param.txt and the zarr stores of the cases)

Writes data/v3/*.json and figures/v3/*.png next to the document and prints the tables in Markdown.

Times: each run writes the time of each output (the chunk file of the temperature store); with outputs at the steps
0, N/2 and N, the time of step 0 is the first output minus the start, and the time per step is the time between two
outputs divided by the steps between them (it includes one write of the outputs in both codes). The comparison uses
the first half (steps 1 to N/2): the two codes make the same Stokes solves there, while the random draws of the
addition and removal of particles have not yet separated them; the time per Stokes solve of the whole run is given too. Stokes solves: the
"Xi =" lines of the C++ log between "step = k" lines, and the "k nonlinear iterations" of the Julia log, from step 1
on (the two count the solves of step 0 differently: the C++ also prints those of the viscosity ramp).
"""
import csv
import json
import re
import statistics as st
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parents[2]
RUNS = Path(sys.argv[1])
DATA, FIG = HERE / "data/v3", HERE / "figures/v3"
DATA.mkdir(parents=True, exist_ok=True); FIG.mkdir(parents=True, exist_ok=True)
JL, CPP, CPP0, INK, GRID = "#2a78d6", "#eb6834", "#b8b6ae", "#52514e", "#e4e3de"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8.5, "axes.edgecolor": GRID, "axes.labelcolor": INK,
                     "xtick.color": INK, "ytick.color": INK, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
                     "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False, "savefig.dpi": 200,
                     "savefig.bbox": "tight", "lines.linewidth": 1.8, "figure.constrained_layout.use": True})
sys.path.insert(0, str(Path(__file__).parent))


def code_of(exe):
    return {"mandyoc": "cpp", "mandyoc_O0": "cpp_O0", "mandyocjll": "jll"}.get(exe, exe)


def param(folder, key):
    m = re.search(rf"^{key}\s*=\s*([^\s#]+)", (folder / "param.txt").read_text(), re.M)
    return m.group(1) if m else None


def solves_per_step(folder, code):
    """Stokes solves of each step >= 1 (dict step -> solves)."""
    log = (folder / "FD.out").read_text(errors="replace")
    out = {}
    if code.startswith("cpp"):
        step = 0
        for line in log.splitlines():
            m = re.match(r"step = (\d+),", line)
            if m:
                step = int(m.group(1))
            elif "Xi =" in line and step > 0:
                out[step] = out.get(step, 0) + 1
    else:
        for m in re.finditer(r"^step (\d+): .*?(\d+) nonlinear iterations", log, re.M):
            if int(m.group(1)) > 0:
                out[int(m.group(1))] = int(m.group(2))
    return out


def read_timing(root):
    rows = []
    for tfile in sorted(root.glob("timing.csv")):
        for r in csv.DictReader(open(tfile)):
            folder = root / r["folder"]
            outs = [float(x) for x in r["outputs"].split(";") if x]
            if not (folder / "param.txt").exists():
                continue
            n = int(float(param(folder, "step_max")))
            code = code_of(r["code"])
            s = solves_per_step(folder, code) if (folder / "FD.out").exists() else {}
            rows.append(dict(label=r["label"], folder=r["folder"], code=code, ranks=int(r["ranks"]), rc=int(r["rc"]),
                             seconds=float(r["seconds"]), steps=n,
                             step0=outs[0] - float(r["start"]) if outs else float("nan"),
                             per_step=(outs[-1] - outs[0]) / n if len(outs) > 1 else float("nan"),
                             solves=sum(s.values()), solves_max=max(s.values()) if s else 0,
                             # first half (outputs 0 and N/2): the two codes still make the same Stokes solves
                             per_step_h1=(outs[1] - outs[0]) / (n // 2) if len(outs) > 2 else float("nan"),
                             solves_h1=sum(v for k, v in s.items() if k <= n // 2)))
    return rows


def med(rows, key):
    v = [r[key] for r in rows if np.isfinite(r[key])]
    return st.median(v) if v else float("nan")


def table(header, lines):
    print("| " + " | ".join(header) + " |")
    print("|" + "|".join("---" if i == 0 else "---:" for i in range(len(header))) + "|")
    for l in lines:
        print("| " + " | ".join(l) + " |")
    print()


def f(x, d=1):
    return "–" if not np.isfinite(x) else f"{x:,.{d}f}".replace(",", " ").replace(".", ",")


rows = read_timing(RUNS)
rows = list({r["folder"]: r for r in rows}.values())          # a case run again: its last run
json.dump(rows, open(DATA / "timing.json", "w"), indent=1)
failed = [r for r in rows if r["rc"] != 0]
if failed:
    print("FAILED:", [(r["folder"], r["rc"]) for r in failed], "\n")
rows = [r for r in rows if r["rc"] == 0]

# ---- E1: physics ladder ----------------------------------------------------------------------------------------
def ladder(prefix, tag):
    lad = [r for r in rows if r["label"].startswith(prefix + "escada")]
    if not lad:
        return
    res_levels = [(res, lvl) for res in ("2km", "1km") for lvl in ("L1", "L2", "L3")]
    lines, summary = [], {}
    for res, lvl in res_levels:
        c = [r for r in lad if f"/{res}/{lvl}/" in r["folder"] and r["code"] == "cpp"]
        j = [r for r in lad if f"/{res}/{lvl}/" in r["folder"] and r["code"] == "jll"]
        o = [r for r in lad if f"/{res}/{lvl}/" in r["folder"] and r["code"] == "cpp_O0"]
        if not c or not j:
            continue
        summary[f"{res}_{lvl}"] = {k: {"step0": med(v, "step0"), "per_step": med(v, "per_step"), "solves": med(v, "solves"),
                                       "per_step_h1": med(v, "per_step_h1"), "solves_h1": med(v, "solves_h1"),
                                       "per_solve": med(v, "per_step") * v[0]["steps"] / med(v, "solves"),
                                       "spread_h1": (max(r["per_step_h1"] for r in v) - min(r["per_step_h1"] for r in v)) / med(v, "per_step_h1"),
                                       "n": len(v)} for k, v in (("cpp", c), ("jll", j), ("cpp_O0", o)) if v}
        s = summary[f"{res}_{lvl}"]
        cc, jj = s["cpp"], s["jll"]
        lines.append([f"{res.replace('km', ' km')}, {lvl}", f"{f(cc['step0'], 0)} / {f(jj['step0'], 0)}",
                      f"{cc['solves_h1']:.0f} / {jj['solves_h1']:.0f}", f(cc["per_step_h1"], 2), f(jj["per_step_h1"], 2),
                      f(jj["per_step_h1"] / cc["per_step_h1"], 2), f(jj["per_solve"] / cc["per_solve"], 2),
                      f(s["cpp_O0"]["per_step_h1"] / cc["per_step_h1"], 2) if "cpp_O0" in s else "–"])
    json.dump(summary, open(DATA / f"escada{tag}.json", "w"), indent=1)
    print(f"Tabela: escada{tag} (medianas de 3 repetições)")
    table(["Caso", "Passo 0, C++ / Julia (s)", "Soluções de Stokes, 1ª metade, C++ / Julia", "Por passo, C++ (s)",
           "Por passo, Julia (s)", "Julia / C++, por passo", "Julia / C++, por solução (rodada inteira)",
           "C++ -O0 / -O2"], lines)
    fig, axes = plt.subplots(1, 2, figsize=(7.4, 2.8), sharey=False)
    for ax, res in zip(axes, ("2km", "1km")):
        x = np.arange(3)
        for k, (code, color, lab) in enumerate((("cpp", CPP, "C++ (-O2)"), ("jll", JL, "Julia"), ("cpp_O0", CPP0, "C++ (-O0)"))):
            y = [summary.get(f"{res}_{l}", {}).get(code, {}).get("per_step_h1", np.nan) for l in ("L1", "L2", "L3")]
            ax.bar(x + (k - 1) * 0.27, y, 0.27, color=color, label=lab)
            for i, l in enumerate(("L1", "L2", "L3")):
                pts = [r["per_step_h1"] for r in lad if f"/{res}/{l}/" in r["folder"] and r["code"] == code]
                ax.plot([x[i] + (k - 1) * 0.27] * len(pts), pts, "o", ms=2.5, color=INK)
        ax.set_xticks(x, ["L1\nviscoplástico", "L2\n+ magmatismo", "L3\n+ sedimentação"])
        ax.set_title(f"malha de {res.replace('km', ' km')}", loc="left"); ax.set_ylabel("tempo por passo (s)")
    axes[0].legend(fontsize=7.5)
    fig.savefig(FIG / f"escada{tag}.png"); plt.close(fig)

# ---- E1: strong scaling ----------------------------------------------------------------------------------------
def scaling(prefix, tag):
    sca = [r for r in rows if r["label"].startswith(prefix + "escala")]
    if not sca:
        return
    out, lines = {}, []
    for code in ("cpp", "jll"):
        rs = sorted((r for r in sca if r["code"] == code), key=lambda r: r["ranks"])
        out[code] = [{"ranks": r["ranks"], "step0": r["step0"], "per_step": r["per_step_h1"], "solves": r["solves_h1"]} for r in rs]
    json.dump(out, open(DATA / f"escala{tag}.json", "w"), indent=1)
    ranks = [r["ranks"] for r in out["cpp"]]
    for i, n in enumerate(ranks):
        c, j = out["cpp"][i], out["jll"][i]
        lines.append([str(n), f(c["step0"], 0), f(j["step0"], 0), f"{c['solves']} / {j['solves']}", f(c["per_step"], 2), f(j["per_step"], 2),
                      f(j["per_step"] / c["per_step"], 2),
                      f(out["cpp"][0]["per_step"] * ranks[0] / (c["per_step"] * n) * 100, 0) + "%",
                      f(out["jll"][0]["per_step"] * ranks[0] / (j["per_step"] * n) * 100, 0) + "%"])
    print(f"Tabela: escalabilidade forte{tag} (L3, 1 km)")
    table(["Processos", "Passo 0, C++ (s)", "Passo 0, Julia (s)", "Soluções, passos 1 a 15, C++ / Julia", "Por passo, C++ (s)", "Por passo, Julia (s)",
           "Julia / C++", "Eficiência C++", "Eficiência Julia"], lines)
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.4, 2.8))
    for code, color, lab in (("cpp", CPP, "C++ (-O2)"), ("jll", JL, "Julia")):
        n = np.array([r["ranks"] for r in out[code]]); t = np.array([r["per_step"] for r in out[code]])
        t0 = np.array([r["step0"] for r in out[code]])
        a.loglog(n, t, "o-", color=color, label=f"{lab}, por passo")
        a.loglog(n, t0 / 10, "s--", color=color, ms=3, lw=1, label=f"{lab}, passo 0 / 10")
        b.semilogx(n, t[0] * n[0] / (t * n) * 100, "o-", color=color, label=lab)
    a.loglog(n, t[0] * n[0] / n, ":", color=INK, lw=1, label="ideal")
    a.set_xlabel("processos MPI"); a.set_ylabel("tempo (s)"); a.legend(fontsize=7)
    a.set_title("tempo por passo", loc="left")
    b.set_xlabel("processos MPI"); b.set_ylabel("eficiência paralela (%)"); b.set_ylim(0, 110)
    b.set_title(f"eficiência em relação a {n[0]} processos", loc="left"); b.legend(fontsize=7.5)
    for ax in (a, b):
        ax.set_xticks(n, [str(k) for k in n]); ax.minorticks_off()
    fig.savefig(FIG / f"escala{tag}.png"); plt.close(fig)


ladder("", "")
scaling("", "")
ladder("seed_", "_seed")
scaling("seed_", "_seed")


# ---- E2: the whole rft_sed_melt ----------------------------------------------------------------------------------
def full_run(label, tag):
    """The whole rft_sed_melt of the runs labelled label: completa{tag}.json/png (and the fields, if there)."""
    full = [r for r in rows if r["label"] == label]
    if not full:
        return
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.4, 2.8))
    res = {}
    for r in full:
        folder = RUNS / r["folder"]
        s = solves_per_step(folder, r["code"])
        steps = np.array(sorted(s)); n = np.array([s[k] for k in steps])
        color = CPP if r["code"] == "cpp" else JL
        lab = "C++ (-O2)" if r["code"] == "cpp" else "Julia"
        a.plot(steps, np.convolve(n, np.ones(25) / 25, mode="same"), color=color, label=lab)
        mem = folder / "memory.csv"
        memd = {}
        if mem.exists():
            m = np.genfromtxt(mem, delimiter=",", names=True)
            m = m[m["processes"] == r["ranks"]]
            memd = {k: float(np.max(m[k]) / 1024) for k in ("rss_sum", "pss_sum", "anon_sum")} if len(m) else {}
        res[r["code"]] = {"seconds": r["seconds"], "steps": int(steps.max()) if len(steps) else 0, "solves": int(n.sum()),
                          "max_solves": int(n.max()) if len(n) else 0, "steps_700": int((n >= 700).sum()),
                          "memory_GB": memd}
    for r in full:
        rr = [x for x in csv.DictReader(open(RUNS / "timing.csv")) if x["folder"] == r["folder"]][0]
        outs = np.array([float(x) for x in rr["outputs"].split(";") if x])
        sp = int(float(param(RUNS / r["folder"], "step_print")))
        b.plot(np.arange(len(outs)) * sp, (outs - float(rr["start"])) / 3600, "o-", ms=2.5,
               color=CPP if r["code"] == "cpp" else JL, label="C++ (-O2)" if r["code"] == "cpp" else "Julia")
    a.set_xlabel("passo"); a.set_ylabel("soluções de Stokes por passo"); a.set_title("média de 25 passos", loc="left"); a.legend()
    b.set_xlabel("passo"); b.set_ylabel("tempo desde o início (h)"); b.set_title("tempo acumulado", loc="left"); b.legend()
    fig.savefig(FIG / f"completa{tag}.png"); plt.close(fig)
    json.dump(res, open(DATA / f"completa{tag}.json", "w"), indent=1)
    print(f"{label}:", json.dumps(res, indent=1))
    if all((RUNS / r["folder"] / "temperature.zarr").exists() for r in full):
        from compare_runs import compare
        d = compare(*(RUNS / r["folder"] for r in sorted(full, key=lambda r: r["code"])))
        json.dump(d, open(DATA / f"completa{tag}_campos.json", "w"), indent=1)
        print(f"{label}, C++ x Julia:", {v: {k: f"{x:.1e}" for k, x in list(s.items())[::8]} for v, s in d.items()})


full_run("completa", "")
full_run("seed_completa", "_seed")

# ---- E3: 3D solvers, RK4, units ------------------------------------------------------------------------------------
sol = [r for r in rows if r["label"].startswith("solvers")]
if sol:
    out, lines = {}, []
    for mesh in ("S", "M", "L"):
        for solver in ("direct", "gamg", "bjacobi"):
            v = {code: [r for r in sol if r["folder"].startswith(f"solvers/{mesh}/{solver}/") and r["code"] == code]
                 for code in ("cpp", "jll")}
            if not v["cpp"] and not v["jll"]:
                continue
            out[f"{mesh}_{solver}"] = {c: {"seconds": med(x, "seconds"), "n": len(x), "solves": med(x, "solves"),
                                           "rc": [r["rc"] for r in x]} for c, x in v.items() if x}
            o = out[f"{mesh}_{solver}"]
            tc, tj = o.get("cpp", {}).get("seconds", np.nan), o.get("jll", {}).get("seconds", np.nan)
            lines.append([mesh, {"direct": "MUMPS", "gamg": "GMRES + GAMG", "bjacobi": "GMRES + bjacobi"}[solver],
                          f(tc, 0), f(tj, 0), f(tj / tc, 2)])
    json.dump(out, open(DATA / "solvers.json", "w"), indent=1)
    print("Tabela: solvers 3D (5 passos; medianas de 3 repetições na malha S)")
    table(["Malha", "Solver", "C++ (s)", "Julia (s)", "Julia / C++"], lines)
for label, name in (("rk4", "rk4"), ("unidades", "unidades")):
    rs = [r for r in rows if r["label"].startswith(label)]
    if rs:
        print(f"{name}:")
        for r in rs:
            print(f"  {r['folder']:32s} {r['code']:8s} rc={r['rc']} {r['seconds']:9.0f} s, solves {r['solves']}")
        json.dump(rs, open(DATA / f"{name}.json", "w"), indent=1)
        print()

# ---- E7: Crameri and van Keken, performance ----------------------------------------------------------------------
cr = [r for r in rows if r["label"].startswith("b2_crameri_200")]
if cr:
    out = {c: {"seconds": med([r for r in cr if r["code"] == c], "seconds"),
               "all": [r["seconds"] for r in cr if r["code"] == c]} for c in ("cpp", "jll")}
    print("Crameri, 200 passos, 24 processos (3 repetições):", {c: (f(v["seconds"], 1), v["all"]) for c, v in out.items()},
          "Julia / C++", f(out["jll"]["seconds"] / out["cpp"]["seconds"], 2))
    sc = [r for r in rows if r["label"].startswith("b2_crameri_escala")]
    out["escala"] = {c: sorted(((r["ranks"], r["seconds"], r["step0"], r["per_step"]) for r in sc if r["code"] == c)) for c in ("cpp", "jll")}
    lines = []
    for (n, tc, c0, pc), (_, tj, j0, pj) in zip(out["escala"]["cpp"], out["escala"]["jll"]):
        n0, t0c, t0j = out["escala"]["cpp"][0][0], out["escala"]["cpp"][0][3], out["escala"]["jll"][0][3]
        lines.append([str(n), f(c0, 1), f(j0, 1), f(pc, 2), f(pj, 2), f(pj / pc, 2), f(t0c * n0 / (pc * n) * 100, 0) + "%",
                      f(t0j * n0 / (pj * n) * 100, 0) + "%"])
    print("Tabela: Crameri, escalabilidade (100 passos)")
    table(["Processos", "Passo 0, C++ (s)", "Passo 0, Julia (s)", "Por passo, C++ (s)", "Por passo, Julia (s)", "Julia / C++",
           "Eficiência C++", "Eficiência Julia"], lines)
    for lab in ("b2_crameri", "b2_crameri_annulus", "b2_vk2d", "b2_vk3d_q2d", "b2_vk3d", "b2_malhas_crameri",
                "b2_malhas_crameri_refined", "b2_malhas_crameri_fine"):
        rs = {r["code"]: r for r in rows if r["label"] == lab}
        log = {}
        for c, r in rs.items():
            s = solves_per_step(RUNS / r["folder"], c)
            log[c] = {"seconds": r["seconds"], "steps": max(s) if s else 0, "solves": sum(s.values()), "ranks": r["ranks"]}
        out[lab] = log
        print(lab, {c: (f(v["seconds"], 0), v["steps"], v["solves"], v["ranks"]) for c, v in log.items()},
              "Julia / C++ " + f(log["jll"]["seconds"] / log["cpp"]["seconds"], 2) if {"cpp", "jll"} <= set(log) else "")
    json.dump(out, open(DATA / "benchmarks.json", "w"), indent=1)


# ---- E9 and E10: -log_view of the diagnostic and of the two PETSc builds -------------------------------------------
EVENTS = ("MatLUFactorNum", "MatSolve", "KSPSolve", "PCSetUp", "MatAssemblyEnd", "MatMult")


def log_view(folder):
    text = (RUNS / folder / "FD.out").read_text(errors="replace")
    out = {}
    m = re.search(r"^Time \(sec\):\s+([0-9.e+]+)", text, re.M)
    if m:
        out["total"] = float(m.group(1))
    for ev in EVENTS:
        m = re.search(rf"^{ev}\s+(\d+)\s+[0-9.]+\s+([0-9.e+-]+)", text, re.M)
        if m:
            out[ev] = {"count": int(m.group(1)), "seconds": float(m.group(2))}
    return out


lv = {}
for r in rows:
    if r["label"].startswith(("petsc_", "diag_prof")):
        lv[r["folder"]] = {"seconds": r["seconds"], "solves": r["solves"], **log_view(r["folder"])}
if lv:
    json.dump(lv, open(DATA / "log_view.json", "w"), indent=1)
    lines = []
    for case, label in (("petsc/rft", "rift 1 km, 30 passos, MUMPS"), ("petsc/S_direct", "model2 S, 5 passos, MUMPS"),
                        ("petsc/S_gamg", "model2 S, 5 passos, GMRES + GAMG")):
        for code, name in (("cpp", "C++"), ("jll", "Julia")):
            old = [v for k, v in lv.items() if k.startswith(case + "/" + code) and not k.startswith(case + "/" + code + "3")]
            new = [v for k, v in lv.items() if k.startswith(case + "/" + code + "3")]
            if not old or not new:
                continue
            to, tn = st.median(v["seconds"] for v in old), st.median(v["seconds"] for v in new)
            lo = st.median(v.get("MatLUFactorNum", {}).get("seconds", np.nan) for v in old)
            ln = st.median(v.get("MatLUFactorNum", {}).get("seconds", np.nan) for v in new)
            so = st.median(v.get("MatSolve", {}).get("seconds", np.nan) for v in old)
            sn = st.median(v.get("MatSolve", {}).get("seconds", np.nan) for v in new)
            lines.append([label, name, f(to, 0), f(tn, 0), f(to / tn, 2), f(lo, 0) + " → " + f(ln, 0),
                          f(so, 0) + " → " + f(sn, 0), f"{old[0]['solves']} / {new[0]['solves']}"])
    print("Tabela: PETSc antigo × -O3 + OpenBLAS (40 processos, nó compartilhado)")
    table(["Caso", "Código", "PETSc antigo (s)", "PETSc novo (s)", "Ganho", "Fatoração LU (s)", "MatSolve (s)",
           "Soluções de Stokes"], lines)
    for k in ("diag/prof/cpp", "diag/prof/jll"):
        if k in lv:
            print(k, json.dumps(lv[k]))
diag = [r for r in rows if r["label"] == "diag_traj"]
if diag:
    print("diag_traj:", [(r["folder"], f(r["seconds"], 0), r["solves"], r["solves_max"]) for r in diag])
    full_s = {r["code"]: solves_per_step(RUNS / r["folder"], r["code"]) for r in rows if r["label"] == "completa"}
    print("completa, passos 1-400:", {c: sum(v for k, v in s.items() if k <= 400) for c, s in full_s.items()})
