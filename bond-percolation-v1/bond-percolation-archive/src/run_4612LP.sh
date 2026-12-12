#!/usr/bin/env bash
# Actions job (c-run.yml): LP-optimal A-unit laws for (4,6,12) region AB, with a pattern search
# over the B-piece law (alpha, beta, gamma1, gamma2), both sides, exact certificates.
# Usage (repo root): bash problems/percolation/src/run_4612LP.sh <budget seconds per side>
set -u
B=${1:-1500}
python3 -m venv .venv && .venv/bin/pip install -q -r requirements.txt scipy
PY=$PWD/.venv/bin/python
cd problems/percolation/src
gcc -O2 -Wall -o closure_flow closure_flow.c
$PY lp4612.py --kinds upper --piece "graph:0.69634716,0;law:0.6,0.05,0.15,0.15" --search 3 --step 0.04 \
    --budget "$B" --certify --cbin ./closure_flow --xout lp_AB_laws.txt > LP_up.txt 2>&1 &
$PY lp4612.py --kinds lower --piece "graph:0.678327193,0.820898436" --search 3 --step 0.04 \
    --budget "$B" --certify --cbin ./closure_flow --xout lp_AB_laws_lo.txt > LP_lo.txt 2>&1 &
wait
for f in LP_up.txt LP_lo.txt; do echo "======== $f"; cat "$f"; done
echo "======== certified A-laws (exact, nonzero entries: partition over the A-unit tips, value)"
cat lp_AB_laws.txt lp_AB_laws_lo.txt 2>/dev/null
