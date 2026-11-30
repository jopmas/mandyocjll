"""Builds apostila_mandyocjll.pdf from apostila_mandyocjll.tex with xelatex:  python3 docs/apostila/build_apostila.py

apostila_mandyocjll.tex is the source of the PDF. The Markdown version (apostila_mandyocjll.md) is kept for reading on
GitHub: edit both when the text changes. The auxiliary files stay in a temporary folder.
"""
import shutil
import subprocess
import tempfile
from pathlib import Path

HERE = Path(__file__).parent
src = HERE / "apostila_mandyocjll.tex"
with tempfile.TemporaryDirectory() as d:
    for _ in range(3):
        r = subprocess.run(["xelatex", "-interaction=nonstopmode", "-halt-on-error", f"-output-directory={d}", src.name],
                           cwd=HERE, capture_output=True, text=True)
    pdf = Path(d, src.with_suffix(".pdf").name)
    if r.returncode or not pdf.exists():
        raise SystemExit(r.stdout[-3000:])
    for line in r.stdout.splitlines():
        if line.startswith("!") or "Missing character" in line or "undefined" in line:
            print(line)
    shutil.copy(pdf, src.with_suffix(".pdf"))
print("ok")
