"""Numerical setup of a scenario in Mandyoc format, with the layout of the numerical_setup.png of tapIOca
(MandyocScenario._plot_setup in tapioca/inputs/svg/scenario.py) and the colors of the videos (estilo.py): layers,
weak seed, initial temperature and yield strength envelope (YSE) at the profile, strain softening, velocity on the side
boundaries, size and resolution of the domain and the properties of the layers. In 3D, the section at the middle of y.

    python fig_setup.py FOLDER OUT.png [X_PROFILE_KM]

FOLDER has param.txt, interfaces.txt, input_temperature_0.txt and, with velocity_from_ascii, input_velocity_0.txt;
x_nodes.txt and z_nodes.txt for a refined mesh. The names and rheologies of the layers come from infos_*.txt of
tapIOca when there is one (and the x of the profile, from its 'Temperature and YSE profiles' line); otherwise the
layers are those of model2 and continental_rift_with_magmatism of Mandyoc (asthenosphere, lithospheric mantle, weak
seed, lithospheric mantle, lower crust, upper crust, air) and the profile is at x = Lx / 4.

The YSE is computed as in MandyocBuilder.calculate_YSE of tapIOca: the smallest of the Drucker-Prager yield stress
(cohesion_max and friction_angle_max of interfaces.txt, or 20 MPa and 15 degrees) and the dislocation creep stress at
1e-15 1/s, with the lithostatic pressure of rho (1 + alpha T), alpha = 3.28e-5 1/K, and g = 10 m/s2.
"""
import re
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Patch

sys.path.insert(0, str(Path(__file__).resolve().parent))
import estilo as es

folder, out = Path(sys.argv[1]), Path(sys.argv[2])
SEC_PER_YEAR = 365.25 * 24 * 3600
EXAMPLE_NAMES = ["asthenosphere", "lithospheric_mantle", "weak_seed", "lithospheric_mantle", "lower_crust", "upper_crust", "air"]
RHEOLOGY = {1.393e-14: "wet olivine", 2.4168e-15: "dry olivine", 2.417e-15: "dry olivine", 8.574e-28: "wet quartz",
            1.0e-18: "air"}
TITLES = {"asthenosphere": "Asthenosphere", "lithospheric_mantle": "Lithospheric mantle", "lower_crust": "Lower crust",
          "upper_crust": "Upper crust", "upper_crust_top": "Upper crust (top)", "sediments": "Sediments",
          "extrusive_basalt": "Extrusive basalt", "air": "Sticky air", "weak_seed": "Weak seed"}


def param(name, default=None):
    m = re.search(rf"(?m)^\s*{name}\s*=\s*([^#\s]+)", (folder / "param.txt").read_text())
    return m[1] if m else default


# ---- the scenario ------------------------------------------------------------------------------------------------
nx, nz, ny = int(param("nx")), int(param("nz")), int(param("ny", "1"))
Lx, Lz, Ly = float(param("lx")), float(param("lz")), float(param("ly", "0"))
three = ny > 1
rows, values = {}, []
for line in open(folder / "interfaces.txt"):
    w = line.split()
    if w and re.match(r"[A-Za-z]", w[0]):
        rows[w[0]] = np.array([float(v) for v in w[1:]])
    elif w:
        values.append([float(v) for v in w])
interfaces = np.array(values)
if three:                                        # x fastest, then y: the section at the middle of y
    interfaces = interfaces.reshape(ny, nx, -1)[ny // 2]
nlayers = interfaces.shape[1] + 1
x = np.loadtxt(folder / "x_nodes.txt") if (folder / "x_nodes.txt").exists() else np.linspace(0, Lx, nx)
zc = np.loadtxt(folder / "z_nodes.txt") if (folder / "z_nodes.txt").exists() else np.linspace(-Lz, 0, nz)
zc = np.sort(zc if zc.min() < 0 else zc - Lz)    # from the bottom, as the rows of the input files
infos = sorted(folder.glob("infos_*.txt"))
if infos:
    names = [None] * nlayers; rheology = [None] * nlayers
    for a, b, name, rh, _, _ in es.layers_from_infos(infos[0]):
        for k in range(a, b + 1):
            names[k], rheology[k] = name, rh.replace("_", " ")
    m = re.search(r"x = ([\d.]+) km", infos[0].read_text().split("Temperature and YSE profiles")[-1])
    x_profile = float(m[1]) * 1e3 if m else Lx / 4
else:
    names = EXAMPLE_NAMES[:nlayers]
    rheology = [RHEOLOGY.get(a, "?") for a in rows["A"]]
    x_profile = Lx / 4
if len(sys.argv) > 3:
    x_profile = float(sys.argv[3]) * 1e3
ix = int(np.argmin(np.abs(x - x_profile)))
sa = -interfaces[ix, -1]                         # thickness of the sticky air at the profile (m)
depth = lambda zz: (np.asarray(zz) + sa) / 1e3   # km, 0 at the initial surface

shape = (nz, ny, nx) if three else (nz, nx)
T = np.loadtxt(folder / "input_temperature_0.txt", skiprows=4).reshape(shape)
T = T[:, ny // 2, :] if three else T
VX = None
if param("velocity_from_ascii", "False") == "True" and (folder / "input_velocity_0.txt").exists():
    V = np.loadtxt(folder / "input_velocity_0.txt", skiprows=4)
    VX = V.reshape(nz, ny, nx, 3)[:, ny // 2, :, 0] if three else V.reshape(nz, nx, 2)[:, :, 0]


def row(name, default):
    return rows[name] if name in rows else np.full(nlayers, default)


# layer code at each node of the profile (interface k is the top of layer k) and the YSE along it
code = np.minimum(np.searchsorted(interfaces[ix], zc, side="right"), nlayers - 1)
rho = rows["rho"][code] * (1 + 3.28e-5 * T[:, ix])
P = np.cumsum((rho * 10.0 * np.gradient(zc))[::-1])[::-1]     # lithostatic pressure from the top
TK = T[:, ix] + 273
sr, R = 1e-15, 8.314
C, A, n, Q, Vv = (rows[k][code] for k in ("C", "A", "n", "Q", "V"))
with np.errstate(over="ignore"):
    viscous = C * A ** (-1 / n) * sr ** ((1 - n) / n) * np.exp((Q + Vv * P) / (n * R * TK)) * sr
cohesion, phi = row("cohesion_max", 20e6)[code], row("friction_angle_max", 15.0)[code]
plastic = cohesion * np.cos(np.radians(phi)) + P * np.sin(np.radians(phi))
YSE = np.minimum(viscous, plastic)
YSE[code == nlayers - 1] = 0.0                   # no strength in the sticky air

# ---- the figure (layout of tapIOca) --------------------------------------------------------------------------------
layers = [(k, k, names[k], (rheology[k] or "?").replace(" ", "_"), rows["C"][k], rows["rho"][k]) for k in range(nlayers)]
colors = es.colors_of(layers)
with plt.rc_context({"xtick.labelsize": 18, "ytick.labelsize": 18}):
    fig, axs = plt.subplots(1, 1, figsize=(14, 6))
    ylimplot = [-Lz / 1000 + sa / 1000, sa / 1000]
    bottom = np.full(len(x), -Lz)
    for k in range(nlayers):
        top = interfaces[:, k] if k < nlayers - 1 else np.zeros(len(x))
        axs.fill_between(x / 1000, depth(bottom), depth(top), color="k" if "seed" in names[k] else colors[k], lw=0)
        bottom = top
    # refined zones (x_nodes.txt, z_nodes.txt): the columns and rows of elements smaller than the largest ones
    refined = []
    for nodes, axis in ((x, "x"), (zc, "z")):
        d = np.diff(nodes)
        if d.max() > 1.05 * d.min():
            fine = d < 1.05 * d.min()
            edges = np.diff(np.r_[0, fine.astype(int), 0])
            for a, b in zip(np.nonzero(edges == 1)[0], np.nonzero(edges == -1)[0]):
                if axis == "x":
                    axs.axvspan(nodes[a] / 1e3, nodes[b] / 1e3, color="k", alpha=0.1, lw=0)
                    for e in (nodes[a], nodes[b]): axs.axvline(e / 1e3, color="k", ls="--", lw=1)
                else:
                    axs.axhspan(depth(nodes[a]), depth(nodes[b]), color="k", alpha=0.1, lw=0)
                    for e in (nodes[a], nodes[b]): axs.axhline(depth(e), color="k", ls="--", lw=1)
            refined.append(axis)
    axs.set_xlim(0, Lx / 1000); axs.set_xticks([]); axs.set_yticks([]); axs.set_ylim(ylimplot)

    def res(nodes, axis):
        d = np.diff(nodes) / 1e3
        return f"{d.min():.3g} to {d.max():.3g} km (shaded: refined)" if axis in refined else f"{d.mean():.3g} km"
    axs.set_xlabel(f"Distance = {Lx / 1000:.0f} km\nResolution = {res(x, 'x')}", fontsize=16)
    if three:
        axs.set_ylabel(f"Depth = {Lz / 1000:.0f} km\nResolution = {res(zc, 'z')}\n"
                       f"Width (y) = {Ly / 1000:.0f} km, {Ly / (ny - 1) / 1000:.3g} km", fontsize=14)
    else:
        axs.set_ylabel(f"Depth = {Lz / 1000:.0f} km\nResolution = {res(zc, 'z')}", fontsize=16)

    # legend: one entry per layer name, top to bottom, with the thickness h (most common along x; range for the
    # bottom layer; maximum for bodies that do not reach both sides)
    def thickness(codes):
        th = np.zeros(len(x)); bottom = np.full(len(x), -Lz)
        for k in range(nlayers):
            top = interfaces[:, k] if k < nlayers - 1 else np.zeros(len(x))
            if k in codes: th += top - bottom
            bottom = top
        th /= 1e3
        if th[0] <= 0 or th[-1] <= 0: return f"{th.max():.0f} km"
        if 0 in codes and np.round(th.min()) != np.round(th.max()): return f"{th.min():.0f}-{th.max():.0f} km"
        vals, counts = np.unique(np.round(th[th > 0], 1), return_counts=True)
        return f"{vals[np.argmax(counts)]:.0f} km" if len(vals) else "0 km"
    groups = {}
    for k in range(nlayers - 1, -1, -1):
        if "seed" not in names[k]:
            groups.setdefault(names[k], []).append(k)
    handles = []
    for name, codes in groups.items():
        k = codes[0]
        color = es.COLOR_SED if es.role(name) == "sediments" else colors[k]
        label = (f"{TITLES.get(name, name.replace('_', ' ').capitalize())}\n{rows['C'][k]:g} x {(rheology[k] or '?')}\n"
                 + fr"$\rho$ = {rows['rho'][k]:.0f} kg/m³" + f"\n$h$ = {thickness(codes)}")
        handles.append(Patch(facecolor=color, edgecolor="black", label=label))
    fig.subplots_adjust(bottom=0.25)

    # weak seed: one annotation per body (group of contiguous columns)
    for k in (k for k in range(nlayers) if "seed" in names[k]):
        base, top = interfaces[:, k - 1], interfaces[:, k]
        present = top > base
        edges = np.diff(np.r_[0, present.astype(int), 0])
        dxs = np.gradient(x)
        for a, b in zip(np.nonzero(edges == 1)[0], np.nonzero(edges == -1)[0]):
            width = dxs[a:b].sum(); thick = (top[a:b] - base[a:b]).max()
            axs.text(x[a:b].mean() / 1000, depth(base[a:b].min()) - 2, f"weak seed\n{width / 1000:.0f}x{thick / 1000:.0f} km²",
                     color="k", fontsize=12, ha="center", va="top")

    # temperature profile
    lith = -depth(interfaces[ix, 0]) if names[0] == "asthenosphere" else None
    axt = axs.inset_axes((0.205, 0, 0.18, 1))
    axt.plot(T[:, ix], depth(zc), "-", color="k", label=f"Lithospheric mantle ({lith:.0f} km)" if lith else "profile")
    axs.plot(x[ix] / 1e3, sa / 1e3 * 0.15, "v", color="k", ms=6)
    axt.legend(loc="lower left", fontsize=8, framealpha=0.9)
    axt.grid(visible=True, axis="x", which="both", ls="--", color="red", alpha=0.3)
    axt.set_ylim(ylimplot); axt.set_yticks([]); axt.set_xticks(np.linspace(0, 1800, 7)); axt.patch.set_alpha(0)
    axt.xaxis.set_ticks_position("top"); axt.tick_params(labelsize=8)
    for s in ("left", "right"): axt.spines[s].set_visible(False)
    axt.set_title("Temperature [°C]", color="k")

    # yield strength envelope
    axsg = axs.inset_axes((0.605, 0, 0.13, 1))
    axsg.plot(YSE / 1e9, depth(zc), "-", color="k")
    axsg.grid(visible=True, axis="x", which="both", ls="--", color="gray", alpha=0.8)
    axsg.set_xticks([0, 0.25, 0.5, 0.75, 1.0]); axsg.set_xlim(-0.1, 1.1); axsg.set_ylim(ylimplot); axsg.set_yticks([])
    axsg.patch.set_alpha(0); axsg.xaxis.set_ticks_position("top")
    for s in ("left", "right"): axsg.spines[s].set_visible(False)
    axsg.set_title(r"$\sigma_{YSE}$ [GPa]"); axsg.tick_params(labelsize=8)

    # strain softening of the friction angle and of the cohesion (values of the upper crust)
    uc = next((k for k in range(nlayers) if names[k].startswith("upper_crust")), 0)
    phi_max, phi_min = row("friction_angle_max", 15.0)[uc], row("friction_angle_min", 2.0)[uc]
    c_max, c_min = row("cohesion_max", 20e6)[uc] / 1e6, row("cohesion_min", 4e6)[uc] / 1e6
    axsf = axs.inset_axes((0.800, 0.15, 0.10, 0.30))
    axsf.patch.set_alpha(0.4)
    fisize = 10
    axsf.plot([0, 0.25, 0.75, 1.0], [phi_max, phi_max, phi_min, phi_min], "k-")
    axsf.set_xlim([0.10, 0.9]); axsf.set_ylim([0, phi_max + 2])
    axsf.set_xticks([0.25, 0.5, 0.75]); axsf.set_xticklabels([0.05, " ", 1.05])
    axsf.tick_params("x", top=True, labeltop=False); axsf.xaxis.set_ticks_position("bottom")
    axsf.set_xlabel(r"$\varepsilon$", fontsize=fisize)
    axsf.set_yticks([phi_min, phi_max]); axsf.set_yticklabels([f"{phi_min:g}°", f"{phi_max:g}°"])
    axsf.set_ylabel(r"$\Phi_{\mathrm{eff}}$", fontsize=fisize); axsf.tick_params(labelsize=fisize)
    axsfC = axsf.twinx(); axsfC.patch.set_visible(False); axsfC.set_ylim([0, phi_max + 2])
    axsfC.set_yticks([phi_min, phi_max]); axsfC.set_yticklabels([f"{c_min:g}", f"{c_max:g}"])
    axsfC.set_ylabel("Cohesion [MPa]", fontsize=fisize, rotation=90); axsfC.tick_params(labelsize=fisize)

    # velocity on the side boundaries: hatches in insets centred on the edges (v = 0 on the boundary)
    if VX is not None:
        scale = 100.0 * SEC_PER_YEAR
        fac = 0.96
        k10 = int(np.argmin(np.abs(depth(zc) - (-10))))       # 10 km below the surface
        v_title = abs(VX[k10, -1] - VX[k10, 0]) * scale             # total extension rate, as in tapIOca
        for column, origin, title in ((-1, fac, f"v = {v_title:.1f} [cm/y]"), (0, -(1 - fac), None)):
            vmax = np.round(max(abs(VX[:, column] * scale)), 0)
            vmax = vmax if vmax > 0 else 1.0
            axv = axs.inset_axes((origin, 0, (1 - fac) * 2, 1))
            axv.fill_betweenx(depth(zc), VX[:, column] * scale, 0, facecolor="none", edgecolor="k", linewidth=0, hatch="---")
            axv.set_ylim(ylimplot); axv.set_yticks([]); axv.set_xticks([]); axv.patch.set_alpha(0)
            if title: axv.set_title(title, fontsize=8)
            axv.set_xlim([-vmax, vmax])
            for side in ["left", "right", "bottom"] + (["top"] if title is None else []):
                axv.spines[side].set_visible(False)
        vmax_left = max(np.round(max(abs(VX[:, 0] * scale)), 0), 1.0)
        hatch_left = (1 - fac) * min(max(-VX[:, 0].min() * scale, 0.0) / vmax_left, 1.0)
        axs.yaxis.set_label_coords(-hatch_left - 0.005, 0.5)

    # legend below the label of the domain, in as few rows as fit
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    width = axs.get_window_extent(renderer).width
    top = axs.transAxes.inverted().transform((0, axs.xaxis.label.get_window_extent(renderer).y0))[1] - 0.02
    for nrows in range(1, len(handles) + 1):
        ncol = int(np.ceil(len(handles) / nrows))
        legend = axs.legend(handles=handles, ncol=ncol, loc="upper center", bbox_to_anchor=(0.5, top), frameon=False,
                            title="Layers properties", title_fontsize=15, fontsize=8, columnspacing=1.0)
        if legend.get_window_extent(renderer).width <= width or ncol == 1:
            break
    fig.savefig(out, bbox_inches="tight", dpi=200)
print(out, "ok")
