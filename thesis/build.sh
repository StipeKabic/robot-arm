#!/bin/sh
# Builds main.pdf. TEXMFHOME holds the packages that the small TeX distribution on this computer lacks.
set -e; cd "$(dirname "$0")"; export TEXMFHOME="$PWD/texmf"
pdflatex -interaction=nonstopmode -halt-on-error main > /dev/null; bibtex main > /dev/null || true
for i in 1 2 3; do pdflatex -interaction=nonstopmode -halt-on-error main > /dev/null; done
grep -E "undefined|Overfull|Output written" main.log || true
