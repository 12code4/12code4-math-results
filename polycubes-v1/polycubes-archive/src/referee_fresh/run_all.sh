#!/bin/sh
# Fresh referee checks (Dec 7). Needs python-flint, sympy. Run from this folder.
set -e
python3 grammar.py
python3 certs.py ../../results/certs-d2-12.json
python3 exactK.py ../../results/certs-d2-12.json
python3 uniform_sym.py
python3 circle.py 100000
python3 realaxis.py
python3 remark_coeff.py
