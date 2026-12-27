#!/bin/sh
cd "$(dirname "$0")/.." && export OMP_NUM_THREADS=4; .venv/bin/python -m cad.massprops | grep ARM; .venv/bin/python -m fem.parts 2.0 "$@" 2>&1 | grep "tets" | cut -c1-60; for p in "$@"; do rm -f out/fem_$p.pkl; done; .venv/bin/python -m fem.report | awk '{k=$1; sub("_c","",k); l[k]=$0} END{for(k in l) print l[k]}' | sort | cut -c1-250; .venv/bin/python -m arm.energy | head -12
