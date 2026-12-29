"""Short runs of the features of mandyocjll on the GPU against the CPU, all from the folders of examples/.

    python test/gpu_features.py OUT [case ...] [--ranks 4] [--threads 10] [--gamg]

Each case is a rift of 201 x 76 nodes (variable_velocity_field with every other column) with one feature turned on, a few steps.
It runs on the CPU (MUMPS, --ranks) and on the GPU (1 rank; solver = direct, cuDSS if it was built, or GAMG with --gamg), and the last
output is compared. The folders of OUT are kept, and a case whose outputs are there is not run again. OUT/results.txt has the table.

--gpu-options "" makes the "GPU" runs on the CPU with 1 rank, to test this script without a GPU.
"""
import argparse
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import xarray as xr

ROOT = Path(__file__).resolve().parent.parent
SEEDS = ["-seed", "0,2", "-strain_seed", "0.0,1.0"]
GPU = "-mat_type aijcusparse -dm_vec_type cuda -use_gpu_aware_mpi 0 -thermal_pc_type jacobi"
GAMG = "-veloc_ksp_type gmres -veloc_pc_type gamg -veloc_pc_gamg_threshold 0.02"
STEPS = 4


def example(name, folder):
    """Inputs of an example, made in a copy of its folder."""
    if not (folder / "param.txt").exists():
        shutil.copytree(ROOT / "examples" / name, folder, dirs_exist_ok=True)
        subprocess.run([sys.executable, "make_inputs.py"], cwd=folder, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    return folder


def edit(folder, **options):
    text = (folder / "param.txt").read_text()
    for key, value in options.items():
        text = re.sub(rf"(?m)^\s*{key}\s*=.*\n?", "", text)
        text = text.rstrip("\n") + f"\n{key} = {value}\n"
    (folder / "param.txt").write_text(text)


def base_rift(out):
    """The rift with every other column of nodes."""
    source, folder = example("variable_velocity_field", out / "example_rift"), out / "base"
    if (folder / "param.txt").exists():
        return folder
    folder.mkdir(parents=True)
    nx, nz = 401, 76
    rows = (source / "interfaces.txt").read_text().splitlines()
    header = [r for r in rows if r[0].isalpha()]
    (folder / "interfaces.txt").write_text("\n".join(header + rows[len(header)::2]) + "\n")
    for name, dof in (("input_temperature_0.txt", 1), ("input_velocity_0.txt", 2)):
        v = np.loadtxt(source / name, skiprows=4).reshape(nz, nx, dof)[:, ::2]
        np.savetxt(folder / name, v.ravel(), header="v1\nv2\nv3\nv4")
    shutil.copy(source / "param.txt", folder)
    edit(folder, nx=(nx + 1) // 2, step_max=STEPS, step_print=STEPS, variable_bcv="False", denok="1.0e-10", Xi_min="1.0e-5",
         print_step_files="False")
    return folder


# ---- cases: each changes a copy of the base folder ------------------------------------------------------------------
def variable_velocity(f):
    edit(f, variable_bcv="True")
    (f / "scale_bcv.txt").write_text("2\n0.015 -1.0\n0.025 0.5\n")


def multi_velocity(f):
    edit(f, multi_velocity="True")
    (f / "multi_veloc.txt").write_text("1\n0.015\n")
    v = np.loadtxt(f / "input_velocity_0.txt", skiprows=4)
    np.savetxt(f / "input_velocity_1.txt", 2 * v, header="v1\nv2\nv3\nv4")


def eclogite(f):
    text = (f / "interfaces.txt").read_text().splitlines()
    text.insert(2, "rho_eclogite 0 0 0 0 3450.0 3450.0 0")
    (f / "interfaces.txt").write_text("\n".join(text) + "\n")
    edit(f, eclogite_pressure="0.8e9", eclogite_temperature_min="300")


def refined(f):
    """Columns and rows of the mesh refined around the centre."""
    fine = f.with_name(f.name + "_refined")
    subprocess.run([sys.executable, ROOT / "tools" / "refined_mesh.py", f, fine, "--x", "700e3", "900e3", "4000", "--z", "-100e3", "0", "2000"],
                   check=True, stdout=subprocess.DEVNULL)
    shutil.rmtree(f)
    fine.rename(f)


def surface(f):
    edit(f, sp_surface_tracking="True", sp_surface_processes="True", sp_mode="diffusion", sp_d_c="1.0")
    (f / "sediment_layers.txt").write_text("0\n5\n")


CASES = {
    "rift": lambda f: None,
    "rk4": lambda f: edit(f, RK4="Runge-Kutta"),
    "variable_velocity": variable_velocity,
    "multi_velocity": multi_velocity,
    "winkler": lambda f: edit(f, winkler_foundation="True", winkler_delta_rho="100.0", bot_normal_velocity="free",
                              left_tangential_velocity="free", right_tangential_velocity="free"),    # the corners too
    "eclogite": eclogite,
    "surface": surface,
    "magmatism": lambda f: (surface(f), edit(f, magmatism="on", magmatism_extraction="on", magmatic_layer="5",
                                                magmatism_Ts0="700.0")),           # a low solidus, so that it melts at once
    "refined": refined,
    "healing": lambda f: edit(f, strain_healing="True"),
    "basal_heat": lambda f: edit(f, basal_heat="0.02"),
    "rheology_0": lambda f: edit(f, rheology_model="0"),
    "rheology_19": lambda f: edit(f, rheology_model="19"),
    "netcdf": lambda f: edit(f, netcdf_output="True"),
    "restart": lambda f: edit(f, snapshot_interval="1.5e4"),
    "restart_netcdf": lambda f: edit(f, snapshot_interval="1.5e4", netcdf_output="True"),
    "two_ranks": refined,                                   # the refined mesh with 2 ranks on the GPU
}
GPU_RANKS = {"two_ranks": 2}


def run(folder, out, ranks, threads, options):
    """Runs mandyocjll unless the run is already complete; returns its log and the seconds of its last step."""
    log = out.with_suffix(".log")
    if not (log.exists() and "\ndone:" in log.read_text()):
        shutil.rmtree(out, ignore_errors=True)
        env = dict(os.environ, JULIA_NUM_THREADS=str(threads))
        command = [ROOT / "bin" / "mandyocjll", "-n", ranks, "-i", folder, "-o", out, *SEEDS, *options]
        with open(log, "w") as f:
            subprocess.run([str(c) for c in command], stdout=f, stderr=subprocess.STDOUT, env=env)
    return log.read_text()


def fields(out):
    """Fields of the last output, in double precision."""
    result = {}
    for name in ("velocity", "pressure", "temperature", "viscosity", "density", "strain", "surface"):
        store = next((p for p in (out / f"{name}.zarr", out / f"{name}.nc") if p.exists()), None)
        if store is None:
            continue
        data = xr.open_zarr(store, consolidated=False) if store.suffix == ".zarr" else xr.open_dataset(store)
        for key in data.data_vars:
            if "time" in data[key].dims and data[key].dtype.kind == "f" and data[key].ndim > 1:
                result[key] = data[key].isel(time=-1).values.astype(float)
    return result


def differences(a, b):
    out = {}
    for key in a.keys() & b.keys():
        x, y = (np.log10(np.abs(v[key]) + 1e-300) if "visc" in key else v[key] for v in (a, b))
        if x.shape != y.shape:
            out[key] = np.inf
            continue
        norm = np.linalg.norm(y)
        out[key] = np.linalg.norm(x - y) / norm if norm > 0 else np.linalg.norm(x)
    return out


def summary(log):
    steps = re.findall(r"(?m)^step (\d+):.*?(\d+) nonlinear iterations", log)
    particles = re.findall(r"(\d+) particles \(", log)
    done = re.search(r"(?m)^done: ([\d.]+) s", log)
    return dict(iterations=[int(n) for _, n in steps], particles=int(particles[-1]) if particles else 0,
                seconds=float(done.group(1)) if done else None, warnings=sorted(set(re.findall(r"(?i)warning:? .*", log))),
                solver=("matrix-free, " if "applied on the GPU" in log else "") + ("cuDSS" if "(cuDSS)" in log else "not cuDSS"))


def restart(folder, out, first, options, threads):
    """Continues `first` from its first checkpoint in another folder: the same outputs as the whole run."""
    checkpoints = sorted(first.glob("checkpoint_*"), key=lambda p: int(p.name.split("_")[1]))
    if not checkpoints:
        return None
    second = out / f"{first.name}_continued"
    log = second.with_suffix(".log")
    if not log.exists() or "\ndone:" not in log.read_text():
        shutil.rmtree(second, ignore_errors=True)
        shutil.copytree(first, second)
        with open(log, "w") as f:
            subprocess.run([str(c) for c in (ROOT / "bin" / "mandyocjll", "-n", 1, "-i", folder, "-o", second, *SEEDS, *options,
                                             "-restart", checkpoints[0].name)], stdout=f, stderr=subprocess.STDOUT,
                           env=dict(os.environ, JULIA_NUM_THREADS=str(threads)))
    return log.read_text(), differences(fields(second), fields(first))


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("out", type=Path)
    p.add_argument("cases", nargs="*", metavar="case", help=" ".join(CASES))
    p.add_argument("--ranks", type=int, default=4)
    p.add_argument("--threads", type=int, default=os.cpu_count())
    p.add_argument("--gamg", action="store_true")
    p.add_argument("--gpu-options", default=GPU)
    p.add_argument("--tolerance", type=float, default=1e-2, help="largest relative difference of the velocity (L2)")
    a = p.parse_args()
    a.out = a.out.resolve()
    a.out.mkdir(parents=True, exist_ok=True)
    options = a.gpu_options.split() + (GAMG.split() if a.gamg else [])
    base, failed, lines = base_rift(a.out), [], []

    def say(text):
        print(text, flush=True)
        lines.append(text)

    for name in a.cases or CASES:
        folder = a.out / f"{name}_inputs"
        if not folder.exists():
            shutil.copytree(base, folder)
            CASES[name](folder)
        start = time.time()
        cpu_log = run(folder, a.out / f"{name}_cpu", a.ranks, 1, [])
        gpu_out = a.out / (f"{name}_gpu" + ("_gamg" if a.gamg else ""))
        gpu_log = run(folder, gpu_out, GPU_RANKS.get(name, 1), a.threads, options)
        c, g = summary(cpu_log), summary(gpu_log)
        if None in (c["seconds"], g["seconds"]):
            failed.append(name)
            log = cpu_log if c["seconds"] is None else gpu_log
            say(f"RESULT FAIL {name}: the run on the {'CPU' if c['seconds'] is None else 'GPU'} stopped: {log.strip().splitlines()[-1][:300]}")
            continue
        d = differences(fields(gpu_out), fields(a.out / f"{name}_cpu"))
        worst = max((v for k, v in d.items() if "velocity" in k.lower() or k.lower() in ("u", "w", "vx", "vz", "velocity_x", "velocity_z")), default=np.inf)
        ok = worst < a.tolerance and g["warnings"] == c["warnings"]
        if name.startswith("restart"):
            again = restart(folder, a.out, gpu_out, options, a.threads)
            if again is None or "\ndone:" not in again[0]:
                ok = False
                say("  restart: no checkpoint or the continued run stopped")
            else:
                say("  restart against the whole run: " + ", ".join(f"{k} {v:.1e}" for k, v in sorted(again[1].items())))
                ok = ok and max(again[1].values()) < 1e-6
        if not ok:
            failed.append(name)
        say(f"RESULT {'OK  ' if ok else 'FAIL'} {name} ({g['solver']}): " + ", ".join(f"{k} {v:.1e}" for k, v in sorted(d.items())))
        say(f"  iterations CPU {c['iterations']} GPU {g['iterations']}; particles {c['particles']} {g['particles']}; "
            f"time CPU {c['seconds']:.0f} s, GPU {g['seconds']:.0f} s; {time.time() - start:.0f} s in all")
        for w in g["warnings"]:
            say("  GPU " + w[:200])
    say(f"{'ALL OK' if not failed else 'FAILED: ' + ' '.join(failed)}")
    with open(a.out / "results.txt", "a") as f:
        f.write("\n".join(lines) + "\n")
    sys.exit(bool(failed))


main()
