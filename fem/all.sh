#!/bin/sh
# coarse then medium mesh for every part (convergence pair)
cd "$(dirname "$0")/.." && export OMP_NUM_THREADS=4
.venv/bin/python -m cad.massprops && .venv/bin/python -m fem.parts 2.0 2>&1 | grep -v C_CONTIG; .venv/bin/python -m fem.parts 1.4 2>&1 | grep -v C_CONTIG; .venv/bin/python -m fem.report
