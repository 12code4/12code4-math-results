#!/usr/bin/env bash
# Actions job (c-run.yml) for the (4,6,12) region-F run and the AB LP-optimal references.
# Usage (repo root): bash problems/percolation/src/run_4612F.sh <search budget seconds>
set -u
B=${1:-3600}
python3 -m venv .venv && .venv/bin/pip install -q -r requirements.txt scipy
PY=$PWD/.venv/bin/python
cd problems/percolation/src
gcc -O2 -Wall -o closure_flow closure_flow.c
gcc -O2 -Wall -o glue_region glue_region.c
echo "== validation"
$PY law4612.py --validate --cglue ./glue_region 2>&1
echo "== start parallel runs $(date -u)"
$PY law4612.py --region F --mode graph --kinds upper --start 0.730664,0.730664,0.69634716,0 \
    --step 0.02 --rounds 3 --budget "$B" --certify --cbin ./closure_flow --cglue ./glue_region > F_upper.txt 2>&1 &
$PY law4612.py --region F --mode graph --kinds lower --start 0.671191407,0.671191407,0.678327193,0.820898436 \
    --step 0.02 --rounds 3 --budget "$B" --certify --cbin ./closure_flow --cglue ./glue_region > F_lower.txt 2>&1 &
( $PY lp4612.py --kinds upper --piece "graph:0.69634716,0" --search 2 --step 0.04 --budget 1500 --certify --cbin ./closure_flow --xout lp_AB_laws.txt
  $PY lp4612.py --kinds lower --piece "graph:0.678327193,0.820898436" --search 2 --step 0.04 --budget 1500 --certify --cbin ./closure_flow --xout lp_AB_laws.txt ) > LP_AB.txt 2>&1 &
wait
echo "== done $(date -u)"
for f in LP_AB.txt F_lower.txt F_upper.txt; do echo "======== $f"; grep -v "flows=" "$f"; done
echo "======== search traces (F)"
grep "flows=" F_upper.txt | sort -t= -k3 | head -5
grep "flows=" F_lower.txt | sort -t= -k3 -r | head -5
echo "======== certified A-laws (exact)"
cat lp_AB_laws.txt 2>/dev/null
