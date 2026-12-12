#!/bin/sh
# Blind referee check of the "uniform" step (claims C1-C6), see notes/referee-uniform.md.
# Run from anywhere:   sh problems/polycubes/src/referee_uniform/run_all.sh
# Needs python3 with python-flint, sympy, mpmath.  Total about 1 minute on 4 cores.
set -e
cd "$(dirname "$0")"
echo "== selftest ==";            python3 selftest.py
echo "== C3 Taylor ==";           python3 c3_taylor.py
echo "== C4 circle (A + B) ==";   python3 c4_circle.py --plain
echo "== C1/C5 on the definition of F_d, d = 13..60 =="; python3 c5_direct.py
echo "== C6 constraint ==";       python3 c6_constraint.py
echo "== extra: C5 on the real axis up to s = 1/4 ==";   python3 c5_real_axis.py
