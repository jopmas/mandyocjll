"""Writes desempenho_cpp_julia_v2.md from v2_template.md: each {{V1:first:last:shift}} is replaced by those lines of
desempenho_cpp_julia.md (version 1, which is not changed), with the headings moved down by `shift` levels.

    python build_v2.py
"""
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
DOC = HERE.parents[1]
v1 = (DOC / "desempenho_cpp_julia.md").read_text().splitlines()


def block(m):
    first, last, shift = (int(x) for x in m.groups())
    lines = v1[first - 1:last]
    if shift:
        lines = [("#" * shift + l) if l.startswith("#") else l for l in lines]
    return "\n".join(lines).strip("\n")


text = re.sub(r"\{\{V1:(\d+):(\d+):(\d+)\}\}", block, (HERE / "v2_template.md").read_text())
(DOC / "desempenho_cpp_julia_v2.md").write_text(text)
labels = re.findall(r"\{#((?:fig|tab):[\w-]+)\}", text)
dup = {l for l in labels if labels.count(l) > 1}
missing = {r for r in re.findall(r"@((?:fig|tab):[\w-]+)", text)} - set(labels)
print(f"desempenho_cpp_julia_v2.md: {len(text.splitlines())} lines; duplicated labels: {dup or 'none'}; "
      f"references without label: {missing or 'none'}")
