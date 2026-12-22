"""Writes the inputs of the benchmarks of the second v3 campaign (7/12/2026): Crameri et al. (2012), case 2, on a
uniform fine mesh, on a refined mesh and in a segment of annulus, and van Keken et al. (1997), case 1a, in 2D, in
3D with one element row in y (quasi-2D) and in 3D with a perturbation in x and y.

    python make_bench_cases.py EXAMPLES OUT [case ...]

EXAMPLES is the examples folder of mandyocjll (Crameri2012_case2 and vanKeken1997_case1a, whose make_inputs.py are
the base of every case). With no case, writes all: crameri, crameri_fine, crameri_refined, crameri_annulus, vk2d,
vk3d_q2d, vk3d.
"""
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np


def base(examples, name):
    """The param.txt and interfaces.txt of an example, from its make_inputs.py."""
    with tempfile.TemporaryDirectory() as t:
        shutil.copy(Path(examples) / name / "make_inputs.py", t)
        subprocess.run([sys.executable, "make_inputs.py"], cwd=t, check=True, capture_output=True)
        param = (Path(t) / "param.txt").read_text()
        props = [ln for ln in (Path(t) / "interfaces.txt").read_text().splitlines()
                 if ln.strip() and ln.split()[0][0].isalpha()]
    return param, props


def setp(text, key, value):
    """Sets the key (keeps the comment) or appends it."""
    new, n = re.subn(rf"^({key}\s*=\s*)[^#\n]*?(\s*(#.*)?)$", rf"\g<1>{value}\g<2>", text, count=1, flags=re.M)
    return new if n else text.rstrip("\n") + f"\n{key} = {value}\n"


def write(out, param, props, columns, extra=None):
    out.mkdir(parents=True, exist_ok=True)
    (out / "param.txt").write_text(param)
    with open(out / "interfaces.txt", "w") as f:
        f.write("\n".join(props) + "\n")
        np.savetxt(f, np.column_stack(columns), fmt="%.3f")
    for name, values in (extra or {}).items():
        np.savetxt(out / name, values, fmt="%.6f")


# ---------------------------------------------------------------------------------------------- Crameri case 2
LX, LZ, AIR, LID, DIAM, CENTER = 2800e3, 850e3, 150e3, 100e3, 100e3, 300e3


def crameri_interfaces(x):
    """plume bottom, plume top, mantle top and lid top at the nodes x (Cartesian)."""
    zc, a = -(LZ - CENTER), DIAM / 2
    h = np.sqrt(np.clip(a**2 - (x - LX / 2)**2, 0, None))
    return [zc - h, zc + h, np.full_like(x, -(AIR + LID)), np.full_like(x, -AIR)]


def crameri_annulus_interfaces(x, R):
    """The same in a segment of annulus: x is the arc at the outer radius R, z = r - R, and the plume is a circle in
    physical coordinates (centre on theta = 0, CENTER above the inner radius)."""
    theta = (x - LX / 2) / R
    rc, a = R - (LZ - CENTER), DIAM / 2
    disc = a**2 - (rc * np.sin(theta))**2
    inside = disc > 0
    h = np.sqrt(np.clip(disc, 0, None))
    bottom = np.where(inside, rc * np.cos(theta) - h - R, rc - R)
    top = np.where(inside, rc * np.cos(theta) + h - R, rc - R)
    return [bottom, top, np.full_like(x, -(AIR + LID)), np.full_like(x, -AIR)]


def graded(segments):
    """Nodes from [(start, end, spacing), ...]: each segment split into round((end - start)/spacing) elements."""
    nodes = [segments[0][0]]
    for a, b, h in segments:
        n = max(1, round((b - a) / h))
        nodes += list(np.linspace(a, b, n + 1)[1:])
    return np.array(nodes)


def crameri_cases(examples, out, cases):
    param, props = base(examples, "Crameri2012_case2")
    param = setp(param, "particles_perturb_factor", "0.0")
    param = setp(param, "zarr_output", "True")
    if "crameri" in cases:                                            # the example (281 x 169, 10 x 5.06 km)
        x = np.linspace(0, LX, 281)
        write(out / "crameri", param, props, crameri_interfaces(x))
    if "crameri_fine" in cases:                                       # uniform 2.5 x 2.5 km
        p = setp(setp(param, "nx", 1121), "nz", 341)
        p = setp(setp(setp(p, "particles_per_element_x", 3), "particles_per_element_z", 50), "particles_per_element", 150)
        write(out / "crameri_fine", p, props, crameri_interfaces(np.linspace(0, LX, 1121)))
    if "crameri_refined" in cases:
        # 2.5 km where the plume rises and the surface lifts (x from 1000 to 1800 km; the top 350 km: air, lid and
        # the 100 km below the lid), 10 km in x and 5 km in z elsewhere, with steps of 5 km between them
        x = graded([(0, 900e3, 10e3), (900e3, 1000e3, 5e3), (1000e3, 1800e3, 2.5e3), (1800e3, 1900e3, 5e3),
                    (1900e3, LX, 10e3)])
        z = graded([(-LZ, -400e3, 5e3), (-400e3, -350e3, 5e3), (-350e3, 0, 2.5e3)])
        p = setp(setp(param, "nx", len(x)), "nz", len(z))
        p = setp(p, "mesh_from_ascii", "True")
        p = setp(setp(setp(p, "particles_per_element_x", 3), "particles_per_element_z", 50), "particles_per_element", 150)
        write(out / "crameri_refined", p, props, crameri_interfaces(x), {"x_nodes.txt": x, "z_nodes.txt": z})
        print(f"crameri_refined: {len(x)} x {len(z)} nodes")
    if "crameri_annulus" in cases:                                    # segment of 2800 km at the outer radius
        R = 6371e3
        x = np.linspace(0, LX, 281)
        p = setp(param, "geometry", "annulus")
        p = setp(p, "outer_radius", R)
        p = setp(p, "angular_span", f"{np.degrees(LX / R):.10f}")
        p = setp(p, "remove_net_rotation", "False")
        write(out / "crameri_annulus", p, props, crameri_annulus_interfaces(x, R))


# ------------------------------------------------------------------------------------ van Keken et al. (1997), 1a
VLX, VLZ = 91.42e3, 100e3


def vk_cases(examples, out, cases):
    param, props = base(examples, "vanKeken1997_case1a")
    param = setp(param, "zarr_output", "True")
    param = setp(param, "free_surface_stab", "False")                # no free surface: fixed top
    if "vk2d" in cases:
        x = np.linspace(0, VLX, 81)
        write(out / "vk2d", param, props, [-0.8 * VLZ + 0.02 * VLZ * np.cos(np.pi * x / VLX)])
    for case, ny, ly in (("vk3d_q2d", 2, VLX / 80), ("vk3d", 41, VLX)):
        if case not in cases:
            continue
        nx = 81 if case == "vk3d_q2d" else 41
        p = setp(param, "dimensions", 3)
        p = setp(setp(setp(p, "nx", nx), "nz", nx), "ny", ny)
        p = setp(p, "ly", ly)
        for side in ("front", "back"):
            p = setp(setp(p, f"{side}_normal_velocity", "fixed"), f"{side}_tangential_velocity", "free")
            p = setp(p, f"{side}_temperature", "free")
        p = setp(p, "particles_per_element", 1100 if case == "vk3d_q2d" else 200)
        x, y = np.linspace(0, VLX, nx), np.linspace(0, ly, ny)
        X, Y = np.meshgrid(x, y)                                      # rows: y outside, x inside (j*Nx + i)
        pert = np.cos(np.pi * X / VLX) * (np.cos(np.pi * Y / ly) if case == "vk3d" else 1.0)
        write(out / case, p, props, [(-0.8 * VLZ + 0.02 * VLZ * pert).ravel()])


if __name__ == "__main__":
    examples, out = sys.argv[1], Path(sys.argv[2])
    cases = sys.argv[3:] or ["crameri", "crameri_fine", "crameri_refined", "crameri_annulus", "vk2d", "vk3d_q2d", "vk3d"]
    crameri_cases(examples, out, cases)
    vk_cases(examples, out, cases)
