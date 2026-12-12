#!/usr/bin/env bash
# CI driver for bridges_tm.c (GitHub Actions via .github/workflows/c-run.yml; never on the owner's PC).
# Build first:  gcc -O2 -fopenmp -frounding-math -o bt problems/saw/src/bridges_tm.c -lm
# Usage: bash problems/saw/src/ci_bridges.sh val | l15 | l16 | v2 | l17
set -euo pipefail
D=problems/saw/src
mode=${1:-val}
pyenv() { python3 -m venv /tmp/venv >/dev/null && /tmp/venv/bin/pip -q install numpy >/dev/null; }
case "$mode" in
  val)   # validation items 1, 2, 4 (series vs brute force; L <= 11 vs the prototype)
    pyenv
    ./bt --series 6 19 | tee series.txt
    /tmp/venv/bin/python $D/bridges_post.py series series.txt
    ./bt --bounds 11 | tee bounds.txt
    /tmp/venv/bin/python $D/bridges_post.py post bounds.txt --compare-proto
    ;;
  l15)   # validation item 3 (anchor: Jensen 2.625622)
    ./bt --run 15 --pred 2.625629 | tee run15.txt
    python3 $D/bridges_post.py post run15.txt
    ;;
  l16)   # production + validation item 5 (re-check with another seed, numbering and thread count)
    ./bt --run 16 --pred 2.62658 --recheck 1 | tee run16.txt
    python3 $D/bridges_post.py post run16.txt
    ;;
  v2)    # re-validation of v2 (staged build, span-at-a-time run, Halley): items 1-5 in one job
    bash $0 val
    bash $0 l15
    bash $0 l16
    ;;
  l17)   # production L = 17 (pred from the gap law fitted through L = 16)
    ./bt --run 17 --pred 2.627417 --recheck 2 | tee run17.txt
    python3 $D/bridges_post.py post run17.txt
    ;;
  *) echo "unknown mode $mode"; exit 2 ;;
esac
