"""Figures of the annulus (whole mantle in 2D) in docs/desempenho, from the data in data/anel/:

    python fig_anel.py MANDYOC_JPM          (MANDYOC_JPM: the checkout of mandyoc_jpm, branch spherical_shell)

- anel_tempo.png: time per step of C++ and Julia (medians and each repetition) and nonlinear iterations per step;
- anel_campos.png: the 30 degree segment at step 20, Julia and C++ minus Julia, in physical coordinates;
- anel_diferencas.png: C++ against Julia along the steps (box, segment and ring), and the full ring against itself
  rotated by half a ring (the thinning at the center and across the seam);
- anel_ht.png: Hernlund and Tackley (2008): the two codes against the paper, and a time series;
- anel_fssa.png: C++ against Julia with the FSSA weight of Julia (default) and of the C++ code (fssa_legacy), in the
  rheologies 9 and 19 and with magmatism, segment and box.

The fields of anel_campos come from data/anel/seca_passo20.npz, written on the machine of the runs by
    python fig_anel.py extrai SECA_CPP SECA_JL data/anel/seca_passo20.npz
(SECA_CPP: the ascii outputs of the C++ code; SECA_JL: the zarr outputs of mandyocjll; step 20).
"""
import csv
import re
import statistics as st
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parents[1]
DATA, FIG = HERE / "data" / "anel", HERE / "figures"
C_CPP, C_JL = "#1f77b4", "#d62728"


def extrai(cpp, jl, out, step=20):
    import zarr
    par = dict(re.findall(r"(?m)^\s*(\w+)\s*=\s*(\S+)", open(f"{jl}/param.txt").read()))
    d = {"R": float(par["outer_radius"]), "span": float(par["angular_span"])}
    fields = {"temperature": ["temperature"], "viscosity": ["viscosity"], "Phi": ["Phi"], "velocity": ["vx", "vz"]}
    for f, comps in fields.items():
        g = zarr.open(f"{jl}/{f}.zarr", mode="r")
        k = [int(s) for s in g["step"][:]].index(step)
        d["x"], d["z"] = np.asarray(g["x"][:]), np.asarray(g["z"][:])
        raw = np.array([float(s) for s in map(str.strip, open(f"{cpp}/{f}_{step}.txt")) if s and (s[0].isdigit() or s[0] in "-.")])
        for j, c in enumerate(comps):
            a = np.asarray(g[c][k], dtype=float)
            d[f"jl_{c}"] = a
            d[f"cpp_{c}"] = raw[j::len(comps)][-a.size:].reshape(a.shape)
    np.savez_compressed(out, **d)


def read(path):
    return list(csv.DictReader(open(path)))


def fig_tempo(plt, jpm):
    perf = jpm / "annulus_benchmarks/performance/results"
    const = [r for r in read(perf / "timings.csv") if r["repetition"] != "0"]
    nonlin = read(perf / "timings_nonlinear.csv")
    cases = [("Viscosidade\nconstante", const, None, 51), ("Setor 30°,\nreologia 19", nonlin, "seca", 20),
             ("Anel completo,\nreologia 19", nonlin, "ringns", 10)]
    fig, ax = plt.subplots(1, 3, figsize=(13, 3.8), gridspec_kw={"width_ratios": [1.1, 1, 1]})
    for i, (label, rows, case, n) in enumerate(cases):
        for j, (code, color) in enumerate((("cpp", C_CPP), ("jl", C_JL))):
            sel = [r for r in rows if r["code"] == code and (case is None or r["case"] == case)]
            reps = sorted({r["repetition"] for r in sel})
            t = {(r["repetition"], int(r["steps"])): float(r["wall_s"]) for r in sel}
            one = st.median(t[(k, 1)] for k in reps)
            per = (st.median(t[(k, n)] for k in reps) - one) / (n - 1)
            each = [(t[(k, n)] - t[(k, 1)]) / (n - 1) for k in reps]
            x = i + (j - 0.5) * 0.36
            ax[0].bar(x, per, 0.34, color=color, alpha=0.8, label=("C++" if code == "cpp" else "Julia") if i == 0 else None)
            ax[0].plot([x] * len(each), each, "k.", ms=4)
            if code == "jl":
                ax[0].text(i, per * 1.6, f"{per / cpp:.2f}", ha="center", fontsize=9)
            else:
                cpp = per
    ax[0].set_yscale("log"); ax[0].set_ylim(0.1, 80)
    ax[0].set_xticks(range(3)); ax[0].set_xticklabels([c[0] for c in cases], fontsize=8)
    ax[0].set_ylabel("tempo por passo (s)"); ax[0].legend(fontsize=8, loc="upper left")
    ax[0].set_title("(a) tempo por passo; razão Julia / C++", fontsize=9)
    for a, case, n, title in ((ax[1], "seca", 20, "(b) setor de 30°, 1 processo"),
                              (ax[2], "ringns", 10, "(c) anel completo, 4 processos")):
        a.plot(*iter_cpp(perf / f"nonlinear_{case}_cpp_{n}_log.txt"), "o", color=C_CPP, mfc="none", label="C++")
        a.plot(*iter_jl(perf / f"nonlinear_{case}_jl_{n}_log.txt"), ".-", color=C_JL, label="Julia")
        a.set_xlabel("passo"); a.set_ylabel("iterações não lineares"); a.set_title(title, fontsize=9)
        a.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(FIG / "anel_tempo.png", dpi=150)


def iter_cpp(path):
    """Nonlinear iterations of each step of a C++ log: the 'Xi =' lines after 'step = N' belong to step N (the ramp
    of step 0 is left out, as in the Julia log, which counts only the last stage)."""
    count, step = {}, 0
    for line in open(path, errors="replace"):
        m = re.match(r"\s*step = (\d+),", line)
        if m:
            step = int(m[1])
        elif re.match(r"\s*Xi = ", line) and step > 0:
            count[step] = count.get(step, 0) + 1
    s = sorted(count)
    return s, [count[k] for k in s]


def iter_jl(path):
    s, n = [], []
    for line in open(path, errors="replace"):
        m = re.match(r"step (\d+):.* (\d+) nonlinear iterations", line)
        if m and int(m[1]) > 0:
            s.append(int(m[1])); n.append(int(m[2]))
    return s, n


def fig_campos(plt):
    d = np.load(DATA / "seca_passo20.npz")
    R, x, z = float(d["R"]), d["x"], d["z"]
    r = R + (z - z.max())                       # z increases upwards; its top is the outer radius
    th = (x - x[-1] / 2) / R
    TH, RR = np.meshgrid(th, r)
    X, Y = RR * np.sin(TH) / 1e3, (RR * np.cos(TH) - R) / 1e3
    sel = np.abs(x - x[-1] / 2) < 700e3
    rows = [("temperatura (°C)", "temperature", lambda a: a, "inferno", "abs"),
            ("log$_{10}$ viscosidade (Pa s)", "viscosity", lambda a: np.log10(np.where(a > 0, a, np.nan)), "viridis", "abs"),
            ("$\\Phi$", "Phi", lambda a: a, "magma", "abs"),
            ("$v_x$ (cm/ano)", "vx", lambda a: a * 3.15576e9, "RdBu_r", "abs")]
    fig, ax = plt.subplots(len(rows), 2, figsize=(12, 10.5))
    for i, (label, key, f, cmap, _) in enumerate(rows):
        jl, cpp = f(d[f"jl_{key}"]), f(d[f"cpp_{key}"])
        if key == "vx":
            v = np.abs(jl[:, sel]).max(); kw = dict(vmin=-v, vmax=v)
        else:
            kw = {}
        p = ax[i, 0].pcolormesh(X[:, sel], Y[:, sel], jl[:, sel], cmap=cmap, shading="gouraud", **kw)
        fig.colorbar(p, ax=ax[i, 0], fraction=0.03, pad=0.01).set_label(label, fontsize=8)
        diff = cpp - jl
        v = max(np.nanmax(np.abs(diff[:, sel])), 1e-30)
        q = ax[i, 1].pcolormesh(X[:, sel], Y[:, sel], diff[:, sel], cmap="RdBu_r", vmin=-v, vmax=v, shading="gouraud")
        fig.colorbar(q, ax=ax[i, 1], fraction=0.03, pad=0.01).set_label("C++ − Julia", fontsize=8)
        rel = v / max(np.nanmax(np.abs(jl[:, sel])), 1e-30)
        ax[i, 0].set_title(f"Julia: {label}", fontsize=9)
        note = "; arredondamento da saída do C++" if key == "temperature" else ""
        ax[i, 1].set_title(f"C++ − Julia (máximo {v:.2g}; {rel:.1e} do máximo{note})" if key != "viscosity"
                           else f"C++ − Julia (máximo {v:.2g} em log$_{{10}}$)", fontsize=9)
        for a in ax[i]:
            a.set_aspect("equal"); a.tick_params(labelsize=7)
            a.set_ylabel("km", fontsize=8)
    for a in ax[-1]:
        a.set_xlabel("km (a partir do centro do setor)", fontsize=8)
    fig.tight_layout()
    fig.savefig(FIG / "anel_campos.png", dpi=150)


def series(path, fields, key="max_rel_diff"):
    out = {f: ([], []) for f in fields}
    for r in read(path):
        if r.get("field") in out and r.get(key):
            out[r["field"]][0].append(int(r["step"])); out[r["field"]][1].append(float(r[key]))
    return out


def fig_diferencas(plt, jpm):
    res = jpm / "annulus_benchmarks/surface/results"
    fields = ["vx", "temperature", "Phi", "viscosity"]
    names = {"vx": "$v_x$", "temperature": "temperatura", "Phi": "$\\Phi$", "viscosity": "viscosidade",
             "log10 visc.": "log$_{10}$ viscosidade", "surface (m)": "superfície (m)"}
    fig, ax = plt.subplots(1, 4, figsize=(16, 3.8))
    styles = {"carta": ("caixa", "-"), "seca": ("setor 30°", "--"), "big": ("anel, R = 10$^6$ km", ":")}
    colors = dict(zip(fields, ["C0", "C1", "C3", "C2"]))
    for case, (label, ls) in styles.items():
        s = series(res / f"{case}_cpp_vs_julia.csv", fields)
        for f in fields:
            ax[0].plot(*s[f], ls, marker=".", color=colors[f], label=f"{names[f]}" if case == "carta" else None)
    ax[0].plot([], [], "k-", label="caixa"); ax[0].plot([], [], "k--", label="setor 30°")
    ax[0].plot([], [], "k:", label="R = 10$^6$ km")
    ax[0].set_title("(a) C++ × Julia: caixa, setor e raio grande", fontsize=9)
    s = series(res / "ringns_cpp_vs_julia.csv", fields)
    for f in fields:
        ax[1].plot(*s[f], ".-", color=colors[f], label=names[f])
    ax[1].set_title("(b) C++ × Julia: anel completo (1001 × 71)", fontsize=9)
    runs = ((DATA / "ringns_center_vs_seam_antes_bug35.csv", "0.6", ":", "sem superfície, antes do bug 35"),
            (res / "ringns_center_vs_seam.csv", "C0", "--", "sem superfície"),
            (res / "ring_center_vs_seam.csv", "C3", ":", "com superfície, empate"),
            (res / "ringa_center_vs_seam.csv", "C3", "-", "com superfície, deslocado"))
    for path, color, ls, lab in runs:
        s = series(path, ["vx", "surface (m)"], key="max_diff")
        ax[2].plot(*s["vx"], ls, marker=".", color=color, label=lab)
        if s["surface (m)"][0]:
            st_, y = s["surface (m)"]
            ax[3].plot(st_[1:], y[1:], ls, marker=".", color=color, label=lab)
    ax[2].set_title("(c) anel, centro × emenda: $v_x$", fontsize=9)
    ax[3].set_title("(d) anel, centro × emenda: superfície", fontsize=9)
    ax[3].set_ylabel("maior diferença (m)")
    for a in ax:
        a.set_yscale("log"); a.set_xlabel("passo"); a.legend(fontsize=7, ncol=2 if a is ax[0] else 1)
    ax[0].set_ylabel("maior diferença relativa")
    fig.tight_layout()
    fig.savefig(FIG / "anel_diferencas.png", dpi=150)


def fig_ht(plt, jpm):
    res = jpm / "annulus_benchmarks/hernlund_tackley_2008/results"
    rows = read(res / "summary.csv")
    cases = sorted({r["case"] for r in rows})
    fig, ax = plt.subplots(1, 3, figsize=(13, 3.8))
    for j, (code, color, lab) in enumerate((("cpp", C_CPP, "C++"), ("jl", C_JL, "Julia"))):
        for k, (q, p, a) in enumerate((("mean", "paper_scaled_cyl", ax[0]), ("v_rms", "paper_v_rms", ax[1]))):
            xs, ys, es = [], [], []
            for i, c in enumerate(cases):
                r = next(r for r in rows if r["case"] == c and r["code"] == code)
                xs.append(i + (j - 0.5) * 0.25); ys.append(float(r[q]) / float(r[p]))
                es.append(float(r["pk_pk" if q == "mean" else "v_rms_pk_pk"]) / 2 / float(r[p]))
            a.errorbar(xs, ys, yerr=es, fmt="o", color=color, ms=4, capsize=2, label=lab)
    for a, t in ((ax[0], "(a) Nu (casos A e B) ou $\\langle T\\rangle$ (C e D) / artigo"),
                 (ax[1], "(b) $v_\\mathrm{rms}$ / artigo")):
        a.axhline(1, color="0.6", lw=0.8)
        a.set_xticks(range(len(cases))); a.set_xticklabels(cases, fontsize=8)
        a.set_title(t, fontsize=9); a.legend(fontsize=8)
    ax[0].set_ylabel("razão (barra: meia variação pico a pico)")
    for code, color, lab, ls in (("cpp", C_CPP, "C++", "-"), ("jl", C_JL, "Julia", "--")):
        s = read(res / f"series/B6_{code}.csv")
        ax[2].plot([float(r["time"]) for r in s], [float(r["Nu_top"]) for r in s], ls, color=color, lw=0.8, label=lab)
    ax[2].set_xlabel("tempo ($D^2/\\kappa$)"); ax[2].set_ylabel("Nu no topo")
    ax[2].set_title("(c) caso B6 ($Ra = 10^6$, $\\eta(T)$)", fontsize=9); ax[2].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(FIG / "anel_ht.png", dpi=150)


def fig_fssa(plt, jpm):
    b = jpm / "annulus_benchmarks"
    fig, ax = plt.subplots(1, 3, figsize=(13, 3.8))
    for a, rheo in ((ax[0], 9), (ax[1], 19)):
        for mode, ls in (("default", "-"), ("fssa_legacy", "--")):
            s = series(b / f"nonlinear_rheology/results/rheology_{rheo}_cpp_vs_julia_{mode}.csv", ["vx", "viscosity"])
            for f, c in (("vx", "C0"), ("viscosity", "C2")):
                a.plot(*s[f], ls, marker=".", color=c, label=f"{'$v_x$' if f == 'vx' else 'viscosidade'}, "
                       f"{'FSSA do Julia' if mode == 'default' else 'fssa_legacy'}")
        a.set_title(f"({'ab'[rheo == 19]}) reologia {rheo}, setor 30°", fontsize=9)
    for name, ls, lab in (("annulus_cpp_vs_julia_default", "-", "setor, FSSA do Julia"),
                          ("annulus_cpp_vs_julia_fssa_legacy", "--", "setor, fssa_legacy"),
                          ("cartesian_cpp_vs_julia_fssa_legacy", ":", "caixa, fssa_legacy")):
        s = series(b / f"magmatism/results/{name}.csv", ["vx", "Phi"])
        ax[2].plot(*s["vx"], ls, marker=".", color="C0", label=f"$v_x$, {lab}")
        ax[2].plot(*s["Phi"], ls, marker=".", color="C3", label=f"$\\Phi$, {lab}")
    ax[2].set_title("(c) magmatismo sem extração (reologia 19)", fontsize=9)
    for a in ax:
        a.set_yscale("log"); a.set_xlabel("passo"); a.legend(fontsize=6.5, handlelength=3.5)
    ax[0].set_ylabel("maior diferença relativa C++ × Julia")
    fig.tight_layout()
    fig.savefig(FIG / "anel_fssa.png", dpi=150)


if __name__ == "__main__":
    if sys.argv[1] == "extrai":
        extrai(*sys.argv[2:5])
    else:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        jpm = Path(sys.argv[1]).expanduser()
        fig_tempo(plt, jpm); fig_campos(plt); fig_diferencas(plt, jpm); fig_ht(plt, jpm); fig_fssa(plt, jpm)
