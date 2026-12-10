"""Builds desempenho_cpp_julia.pdf from desempenho_cpp_julia.md with xelatex:  python3 docs/desempenho/scripts/build_pdf.py
Another document: python3 docs/desempenho/scripts/build_pdf.py path/to/file.md  (writes path/to/file.pdf; figures are
relative to its folder). The LaTeX goes to path/to/file.tex too, which xelatex builds by itself in that folder; the
Markdown stays the source: edit it and run this again. The Markdown converter that docs/apostila/build_apostila.py used before the handbook was
written in LaTeX.

Markdown accepted: front matter (title, subtitle, author, date), # ## ### headings (numbered), paragraphs, **bold**,
*italic*, `code`, $math$, $$ display math $$ (on lines of their own), [text](url), lists (- and 1.), tables (|),
```code``` blocks, ```latex``` blocks (copied as they are), ![caption](figures/file.png) and \\newpage.
Cross references: ![caption](figures/file.png){#fig:name} labels a figure; a line `Tabela: caption {#tab:name}` right
before a table gives it a caption and a label; @fig:name and @tab:name in the text give their numbers.
"""
import re
import shutil
import sys
import subprocess
import tempfile
from pathlib import Path

src = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else Path(__file__).parents[1] / "desempenho_cpp_julia.md"
HERE = src.parent
_, head, body = src.read_text().split("---\n", 2)
meta = dict(re.findall(r'(?m)^(\w+): "?(.*?)"?$', head))
SPECIAL = {"\\": r"\textbackslash{}", "{": r"\{", "}": r"\}", "_": r"\_", "%": r"\%", "&": r"\&",
           "#": r"\#", "$": r"\$", "^": r"\^{}", "~": r"\~{}"}


def esc(s):
    return "".join(SPECIAL.get(c, c) for c in s)


def code(s):
    return r"\texttt{" + re.sub(r"(\\_|/|:|\(|,|\.)", r"\1\\allowbreak{}", esc(s)) + "}"


def quotes(s, before):
    """The straight double quotes of the Markdown as LaTeX quotes: ``word'' (opening after a space, a bracket or the start
    of the text, closing otherwise)."""
    prev = "".join(before)[-1:] or " "
    res = []
    for c in s:
        if c == '"':
            res.append("``" if prev in " ([{\u2014-/" else "''")
        else:
            res.append(c)
        prev = c
    return "".join(res)


def inline(s):
    out = []
    for p in re.split(r"(`[^`]*`|\$[^$]+\$|\*\*(?:\*[^*\s][^*]*\*|[^*])+\*\*|\*[^*\s][^*]*\*|\[[^\]]+\]\([^)]+\)|@(?:fig|tab):[\w-]+)", s):
        if re.fullmatch(r"@(?:fig|tab):[\w-]+", p):
            out.append(r"\ref{" + p[1:] + "}")
        elif p.startswith("`") and len(p) > 1:
            out.append(code(p[1:-1]))
        elif p.startswith("$") and len(p) > 2:
            out.append(p)
        elif p.startswith("**") and len(p) > 4:
            out.append(r"\textbf{" + inline(p[2:-2]) + "}")
        elif p.startswith("*") and len(p) > 2:
            out.append(r"\textit{" + inline(p[1:-1]) + "}")
        elif p.startswith("[") and "](" in p:
            text, url = re.match(r"\[([^\]]+)\]\(([^)]+)\)", p).groups()
            out.append(r"\href{" + url.replace("%", r"\%").replace("#", r"\#") + "}{" + inline(text) + "}")
        else:
            out.append(quotes(esc(p), out))
    return "".join(out)


def table(rows, caption=None):
    sep = rows.pop(1)
    k = len(sep)
    w = [max(3, len(c)) for c in sep]
    if sum(w) < 60:
        w = [max(6, min(30, max(len(r[n]) for r in rows))) for n in range(k)]
    w = [x / sum(w) * (0.98 - 0.025 * k) for x in w]
    spec = "".join(r">{\raggedright\arraybackslash}p{%.3f\linewidth}" % x for x in w)
    body = [" & ".join(inline(c) for c in r) + r"\\" for r in rows[1:]]
    head = " & ".join(r"\textbf{" + inline(c) + "}" for c in rows[0]) + r"\\\midrule"
    if len(rows) <= 15 and sum(len(c) for r in rows for c in r) <= 1500:
        # a short table never needs to break: a plain tabular, kept in one piece. A longtable that starts near the bottom of a
        # page when a float is placed at the top of it runs over the bottom margin (longtable measures the space before the
        # float is known), which a tabular does not.
        o = [r"\needspace{%d\baselineskip}" % (len(rows) + 5), r"{\small\begin{center}"]
        if caption:
            text, label = caption
            o.append(r"\captionof{table}{" + inline(text) + "}" + (r"\label{" + label + "}" if label else ""))
            o.append(r"\vspace{-0.4\baselineskip}")
        o.append(r"\begin{tabular}{" + spec + "}")
        o.append(r"\toprule" + head)
        o += [r + r"\thinrule" for r in body[:-1]] + body[-1:] + [r"\bottomrule\end{tabular}\end{center}}"]
        return o
    o = [r"\needspace{%d\baselineskip}" % min(len(rows) + 3, 12), r"{\small\begin{longtable}{" + spec + "}"]
    first = cont = ""
    if caption:
        text, label = caption
        first = r"\caption{" + inline(text) + "}" + (r"\label{" + label + "}" if label else "") + r"\\"
        cont = r"\caption[]{(continuação)}\\"
    # the head of the first page with the caption, and that of the next pages with "(continuação)"
    o.append(first + r"\toprule" + head + r"\endfirsthead")
    o.append(cont + r"\toprule" + head + r"\endhead\endfoot\bottomrule\endlastfoot")
    o += [r + r"\thinrule" for r in body[:-1]] + body[-1:] + [r"\end{longtable}}"]
    return o


L = body.split("\n")
o = []
pending_caption = None
i = 0
while i < len(L):
    l = L[i]
    if l.startswith("```"):
        lang = l[3:].strip()
        j = i + 1
        while not L[j].startswith("```"):
            j += 1
        if lang == "latex":
            o += L[i + 1:j]
        else:
            o += [r"\begin{Verbatim}[fontsize=\footnotesize,frame=leftline,framesep=3mm]"] + L[i + 1:j] + [r"\end{Verbatim}"]
        i = j
    elif l.strip() == "$$":
        j = i + 1
        while L[j].strip() != "$$":
            j += 1
        o += [r"\begin{equation*}"] + L[i + 1:j] + [r"\end{equation*}"]
        i = j
    elif l.startswith("### "):
        o.append(r"\subsection{" + inline(l[4:]) + "}")
    elif l.startswith("## "):
        o.append(r"\section{" + inline(l[3:]) + "}")
    elif l.startswith("# "):
        o.append(r"\chapter{" + inline(l[2:]) + "}")
    elif l.startswith("!["):
        cap, path, label = re.match(r"!\[(.*)\]\(([^)]+)\)(?:\{#([\w:-]+)\})?\s*$", l).groups()
        o += [r"\begin{figure}[htbp]\centering", r"\includegraphics[width=\linewidth]{" + path + "}",
              r"\caption{" + inline(cap) + "}" + (r"\label{" + label + "}" if label else ""), r"\end{figure}"]
    elif l.startswith("Tabela: ") and i + 1 < len(L) and L[i + 1].startswith("|"):
        m = re.match(r"Tabela: (.*?)\s*(?:\{#([\w:-]+)\})?\s*$", l)
        pending_caption = (m[1], m[2])
    elif l.startswith("|"):
        rows = []
        while i < len(L) and L[i].startswith("|"):
            rows.append([c.strip() for c in L[i].strip().strip("|").split("|")])
            i += 1
        i -= 1
        o += table(rows, pending_caption)
        pending_caption = None
    elif re.match(r"(\d+\.|-) ", l):
        env = "itemize" if l[0] == "-" else "enumerate"
        o.append(r"\begin{%s}" % env)
        if env == "enumerate" and int(l.split(".")[0]) > 1:     # a list that continues after a code block
            o[-1] += r"\setcounter{enumi}{%d}" % (int(l.split(".")[0]) - 1)
        while i < len(L) and (re.match(r"(\d+\.|-) ", L[i]) or (L[i].startswith("  ") and L[i].strip())):
            if L[i].startswith("  "):
                o[-1] += " " + inline(L[i].strip())
            else:
                o.append(r"\item " + inline(re.sub(r"^(\d+\.|-) ", "", L[i])))
            i += 1
        o.append(r"\end{%s}" % env)
        i -= 1
    elif l.startswith("\\newpage"):
        o.append(r"\clearpage")
    else:
        o.append(inline(l))
    i += 1

tex = r"""% !TEX program = xelatex
% (LaTeX Workshop in VSCode reads the line above; fontspec needs xelatex or lualatex, not pdflatex)
\documentclass[10pt,a4paper,oneside]{report}
\usepackage[a4paper,margin=2.3cm]{geometry}
\usepackage{fontspec,longtable,booktabs,array,fancyvrb,needspace,graphicx,amsmath,xcolor,caption}
\usepackage{colortbl}\newcommand{\thinrule}{\arrayrulecolor{black!22}\specialrule{0.3pt}{1.2pt}{1.2pt}\arrayrulecolor{black}}
\usepackage[portuguese]{babel}
\usepackage{tikz}\usetikzlibrary{positioning,arrows.meta,shapes.geometric}
\usepackage[hidelinks]{hyperref}
\setmainfont{Helvetica Neue}\setmonofont[Scale=0.82]{Menlo}
\setlength{\parindent}{0pt}\setlength{\parskip}{5pt}\raggedbottom\emergencystretch=3em
\captionsetup{font=small,labelfont=bf}
\usepackage{titlesec}
\titleformat{\chapter}[hang]{\Huge\bfseries}{\thechapter}{0.6em}{}
\titlespacing*{\chapter}{0pt}{-10pt}{18pt}
\begin{document}
\begin{titlepage}\centering
\vspace*{5cm}{\Huge\bfseries @TITLE@\par}\vspace{8mm}{\Large @SUB@\par}\vspace{14mm}{\large @AUTHOR@\par}\vspace{4mm}{@DATE@\par}
\vfill
\end{titlepage}
\tableofcontents
@BODY@
\end{document}
"""
for key, val in (("@TITLE@", esc(meta["title"])), ("@SUB@", esc(meta["subtitle"])), ("@AUTHOR@", esc(meta.get("author", ""))),
                 ("@DATE@", esc(meta["date"])), ("@BODY@", "\n".join(o))):
    tex = tex.replace(key, val)
src.with_suffix(".tex").write_text(tex)
with tempfile.TemporaryDirectory() as d:
    Path(d, "a.tex").write_text(tex)
    env = dict(__import__("os").environ, TEXINPUTS=f"{HERE}//:")
    for _ in range(3):
        r = subprocess.run(["xelatex", "-interaction=nonstopmode", "a.tex"], cwd=d, capture_output=True, text=True, env=env)
    if not Path(d, "a.pdf").exists():
        raise SystemExit(r.stdout[-3000:])
    for line in r.stdout.splitlines():
        if line.startswith("!") or "Missing character" in line:
            print(line)
    shutil.copy(Path(d, "a.pdf"), src.with_suffix(".pdf"))
print("ok")
