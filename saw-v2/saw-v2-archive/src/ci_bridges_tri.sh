#!/usr/bin/env bash
# CI driver for bridges_tri.c (GitHub Actions via .github/workflows/c-run.yml; never on the owner's PC).
# Build first:  gcc -O2 -fopenmp -frounding-math -o btri problems/saw/src/bridges_tri.c -lm
# Usage: bash problems/saw/src/ci_bridges_tri.sh val | run L PRED [RECHECK] | all
set -euo pipefail
D=problems/saw/src
mode=${1:-val}
PY=/tmp/venv/bin/python
pyenv() { [ -x $PY ] || { python3 -m venv /tmp/venv >/dev/null && /tmp/venv/bin/pip -q install numpy >/dev/null; }; }
case "$mode" in
  val)   # brute force vs TM series; bounds L <= 10 vs the Python prototype (all digits, B_l intervals)
    pyenv
    { ./btri --brute 6 15; ./btri --series 6 15; } | tee series_tri.txt
    $PY $D/bridges_tri_post.py series series_tri.txt
    ./btri --bounds 10 | tee bounds_tri.txt
    $PY $D/bridges_tri_post.py post bounds_tri.txt --compare-proto --proto-max 9
    ;;
  run)   # production span L: Halley step from 1/PRED, x_c = x1 (1 + 1e-8)
    L=$2; P=$3; RC=${4:-0}
    ./btri --run "$L" --pred "$P" --eps 1e-8 --recheck "$RC" | tee run_tri$L.txt
    python3 $D/bridges_tri_post.py post run_tri$L.txt --cert-out cert_tri_L{L}.txt --source "run_tri$L"
    cat cert_tri_L$L.txt
    ;;
  all)   # predictions from the gap law fitted on certified L <= 10 (run 38778416712)
    bash $0 val
    bash $0 run 11 4.11533
    bash $0 run 12 4.11899 1
    bash $0 run 13 4.12204 2
    ;;
  *) echo "unknown mode $mode"; exit 2 ;;
esac
