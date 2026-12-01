"""Style of the lithology plots of docs/desempenho: the colors, the strain shading, the isotherms and the legend of the
layers of functions/mandyocIO.py of post_processing (the videos and snapshots of the scenarios), copied here so that
the scripts need only numpy, matplotlib and zarr.

- Lithology: one color per layer code; the sediments deposited by Mandyoc (one code per time interval) alternate the
  four SEDIMENT_COLORS, and get COLOR_SED in the legend.
- Strain: log10 of the accumulated strain over the lithology, Greys with alpha 0.2 between -0.5 and 0.7, and its bar.
- Isotherms of 550, 800 and 1300 C in red.
- Legend 'Layers properties' below the axes: title, scale factor x rheology and density of each layer, top to bottom.
"""
import re

import numpy as np
from matplotlib.colors import ListedColormap, to_rgb
from matplotlib.patches import Patch
from matplotlib.ticker import FormatStrFormatter
from mpl_toolkits.axes_grid1.inset_locator import inset_axes

cr = 255.0
COLOR_AIR = (1.0, 1.0, 1.0)
COLOR_SED = (241 / cr, 184 / cr, 68 / cr)
COLOR_UC = (228 / cr, 156 / cr, 124 / cr)
COLOR_LC = (240 / cr, 209 / cr, 188 / cr)
COLOR_LIT = (155 / cr, 194 / cr, 155 / cr)
COLOR_AST = (207 / cr, 226 / cr, 205 / cr)
COLOR_BAS = to_rgb("xkcd:dark grey blue")
SEDIMENT_COLORS = [(242 / cr, 212 / cr, 74 / cr), (156 / cr, 107 / cr, 60 / cr), (232 / cr, 190 / cr, 90 / cr),
                   (214 / cr, 140 / cr, 64 / cr)]
ROLES = {"air": ("Sticky air", COLOR_AIR), "sediments": ("Sediments", COLOR_SED), "extrusive_basalt": ("Extrusive basalt", COLOR_BAS),
         "upper_crust": ("Upper crust", COLOR_UC),
         "lower_crust": ("Lower crust", COLOR_LC), "lithospheric_mantle": ("Lithospheric mantle", COLOR_LIT),
         "asthenosphere": ("Asthenosphere", COLOR_AST)}
STRAIN = dict(vmin=-0.5, vmax=0.7, alpha=0.2)
ISOTHERMS = [550, 800, 1300]
TOP = 40.0                      # km of sticky air: the initial surface is at depth 0


def role(name):
    for r in ROLES:
        if name.startswith(r):
            return r
    return "lithospheric_mantle" if "seed" in name else name


def layers_from_infos(path):
    """Layers of a tapIOca scenario from its infos_*.txt: list of (first code, last code, name, rheology, C, rho)."""
    layers = []
    for line in open(path):
        m = re.match(r"\s*(\d+)(?:-(\d+))?: (\w+) \((\w+)\):.*C = ([\d.eE+-]+), rho = ([\d.eE+-]+)", line)
        if m:
            a = int(m[1]); b = int(m[2]) if m[2] else a
            layers.append((a, b, m[3], m[4], float(m[5]), float(m[6])))
    return layers


def colors_of(layers):
    """One color per code; the sediment codes alternate SEDIMENT_COLORS."""
    n = max(b for _, b, *_ in layers) + 1
    colors = [COLOR_AIR] * n
    for a, b, name, *_ in layers:
        r = role(name)
        for k, code in enumerate(range(a, b + 1)):
            colors[code] = SEDIMENT_COLORS[k % 4] if r == "sediments" and b > a else ROLES.get(r, (None, COLOR_LIT))[1]
    return colors


def layer_handles(layers):
    """Entries of the legend, top to bottom, one per role (the weak seed and the top of the upper crust are left out)."""
    seen, handles = set(), []
    for a, b, name, rheology, C, rho in reversed(layers):
        r = role(name)
        if r in seen or "seed" in name:
            continue
        seen.add(r)
        title, color = ROLES[r]
        label = f"{title}\n{C:g} x {rheology.replace('_', ' ')}\n" + fr"$\rho$ = {rho:.0f} kg/m³"
        handles.append(Patch(facecolor=color, edgecolor="black", label=label))
    return handles


def layers_legend(fig, handles, fontsize=8, title_fontsize=10):
    return fig.legend(handles=handles, ncol=len(handles), loc="outside lower center", frameon=False,
                      title="Layers properties", title_fontsize=title_fontsize, fontsize=fontsize, columnspacing=1.0)


def plot_lithology(ax, lith, strain, temperature=None, label_x=None):
    """lith, strain, temperature: (x, z, values) with x, z in m (the nodes, not always uniform) and values (z, x); the
    depth is z + TOP km. The strain is not shaded in the air (the last code), as in mandyocIO.py. label_x: x (km) of
    the labels of the isotherms, one per isotherm (None: no labels)."""
    x, z, codes, colors = lith
    ax.pcolormesh(x / 1e3, z / 1e3 + TOP, codes, cmap=ListedColormap(colors), vmin=-0.5, vmax=len(colors) - 0.5,
                  shading="nearest", rasterized=True)
    xs, zs, e = strain                          # bilinear on the lithology grid, without the air
    e = np.array([np.interp(x, xs, row) for row in np.asarray(e, float)])
    e = np.array([np.interp(z, zs, col) for col in e.T]).T
    with np.errstate(divide="ignore", invalid="ignore"):
        log_e = np.where((codes == len(colors) - 1) | (e <= 0), np.nan, np.log10(e))
    ax.pcolormesh(x / 1e3, z / 1e3 + TOP, log_e, cmap="Greys", shading="nearest", zorder=50, rasterized=True, **STRAIN)
    if temperature is not None:
        xt, zt, T = temperature
        cs = ax.contour(xt / 1e3, zt / 1e3 + TOP, T, levels=ISOTHERMS, colors="red", linewidths=1.0, zorder=60)
        if label_x is not None:                 # each label where its isotherm crosses x = label_x[k]
            places = []
            for level, xl in zip(ISOTHERMS, label_x):
                col = T[:, int(np.argmin(np.abs(xt / 1e3 - xl)))]
                k = np.nonzero(np.diff(np.sign(col - level)))[0][-1]     # the shallowest crossing
                places.append((xl, zt[k] / 1e3 + TOP))
            ax.clabel(cs, cs.levels, fmt="%.0f°C", inline=True, fontsize=7, manual=places)


def strain_bar(ax, position=(0.02, 0.06), loc="lower left", width=1.0, height=0.1, fsize=7):
    """Bar of the strain shading over white, of fixed size in inches (plot_strain_legend of mandyocIO.py)."""
    bar = inset_axes(ax, width=width, height=height, loc=loc, bbox_to_anchor=position, bbox_transform=ax.transAxes,
                     borderpad=0)
    bar.set_facecolor("white")
    bar.imshow(np.linspace(STRAIN["vmin"], STRAIN["vmax"], 100)[None, :], extent=[STRAIN["vmin"], STRAIN["vmax"], 0, 1],
               cmap="Greys", aspect="auto", **STRAIN)
    bar.set_xlabel(r"log$(\varepsilon_{II})$", size=fsize, labelpad=1)
    bar.tick_params(axis="x", labelsize=fsize, pad=1)
    bar.set_xticks(np.linspace(STRAIN["vmin"], STRAIN["vmax"], 3)); bar.set_yticks([])
    bar.xaxis.set_major_formatter(FormatStrFormatter("%.1f"))
    bar.set_zorder(100)
    return bar
