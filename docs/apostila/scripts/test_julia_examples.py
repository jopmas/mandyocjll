"""Runs the Julia examples of apostila_julia.tex:  python3 docs/apostila/scripts/test_julia_examples.py

Every codeblock runs in order, in the same Julia session, in a temporary folder and environment with the packages the
examples use. Blocks of shell commands, of the package manager and of plots (CairoMakie, a long install) are skipped.
"""
import re
import subprocess
import sys
import tempfile
from pathlib import Path

TEX = Path(__file__).parents[1] / "apostila_julia.tex"
PACKAGES = ["DataFrames", "CSV", "NCDatasets", "DimensionalData", "OffsetArrays"]
SKIP = ("curl ", "julia --", "Pkg.activate", "CairoMakie")

blocks = re.findall(r"\\begin\{codeblock\}\n(.*?)\\end\{codeblock\}", TEX.read_text(), re.S)
with tempfile.TemporaryDirectory() as d:
    jl = ["using Pkg; Pkg.activate(@__DIR__; io=devnull)",
          "Pkg.add([" + ", ".join(f'"{p}"' for p in PACKAGES) + "]; io=devnull)",
          "failed = 0"]
    ran = 0
    for n, b in enumerate(blocks, 1):
        if any(s in b for s in SKIP):
            continue
        Path(d, f"block{n}.jl").write_text(b)
        ran += 1
        jl += ["try",
               f'    include(joinpath(@__DIR__, "block{n}.jl")); println("block {n}: ok")',
               "catch e",
               "    global failed += 1",
               f'    println("block {n}: ", sprint(showerror, e))',
               "end"]
    jl.append("exit(failed)")
    Path(d, "examples.jl").write_text("\n".join(jl))
    r = subprocess.run(["julia", "--startup-file=no", "examples.jl"], cwd=d, capture_output=True, text=True)
print(r.stdout + r.stderr[-3000:])
print(f"{ran} blocks run, {len(blocks) - ran} skipped")
sys.exit(r.returncode)
