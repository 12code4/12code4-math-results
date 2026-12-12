#!/usr/bin/env bash
# Actions job (c-run.yml): refine the (4,6,12) region-F optima of run 38828982391.
# graph pieces with finer steps, and free piece laws (mode full: h1,h2,alpha,beta,gamma1,gamma2; b dependent),
# started at the same points.  Usage (repo root): bash problems/percolation/src/run_4612F2.sh <budget s>
set -u
B=${1:-3000}
python3 -m venv .venv && .venv/bin/pip install -q -r requirements.txt scipy
PY=$PWD/.venv/bin/python
cd problems/percolation/src
gcc -O2 -Wall -o closure_flow closure_flow.c
gcc -O2 -Wall -o glue_region glue_region.c
C="--certify --cbin ./closure_flow --cglue ./glue_region --budget $B"
$PY law4612.py --region F --mode graph --kinds upper --start 0.713164,0.724414,0.71509716,0.09125 --step 0.005 --rounds 3 $C > Fu_graph.txt 2>&1 &
$PY law4612.py --region F --mode full --kinds upper --start 0.713164,0.724414,0.548545,0.007407,0.185143,0.185143 --step 0.01 --rounds 3 $C > Fu_full.txt 2>&1 &
$PY law4612.py --region F --mode graph --kinds lower --start 0.669941407,0.693691407,0.649577193,0.770898436 --step 0.005 --rounds 3 $C > Fl_graph.txt 2>&1 &
$PY law4612.py --region F --mode full --kinds lower --start 0.669941407,0.693691407,0.772906,0.094663,0.05215,0.05215 --step 0.01 --rounds 3 $C > Fl_full.txt 2>&1 &
wait
for f in Fu_graph.txt Fu_full.txt Fl_graph.txt Fl_full.txt; do echo "======== $f"; grep -v "flows=" "$f"; echo "-- last search points:"; grep "flows=" "$f" | tail -3; done
