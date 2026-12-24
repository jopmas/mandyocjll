#!/bin/sh
# compila a apostila (xelatex, três passadas)
cd "$(dirname "$0")" || exit 1
for i in 1 2 3; do xelatex -interaction=nonstopmode -halt-on-error apostila_anel_placas.tex > /dev/null || { tail -30 apostila_anel_placas.log; exit 1; }; done
grep -E "Overfull|Missing character|undefined|pages" apostila_anel_placas.log | sort | uniq -c
