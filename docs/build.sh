#!/bin/sh
set -e; cd "$(dirname "$0")"; export TEXMFHOME="$PWD/../thesis/texmf" TEXINPUTS=".:../thesis:"
for d in manual test_plan safety_file; do for i in 1 2 3; do pdflatex -interaction=nonstopmode -halt-on-error $d > $d.stdout || { grep -A3 "^!" $d.stdout; exit 1; }; done; rm $d.stdout; echo "$d: $(grep -c Overfull $d.log) overfull, $(grep -c 'undefined' $d.log) undefined, $(grep -o 'Output written.*' $d.log)"; done
rm -f *.aux *.toc *.out
