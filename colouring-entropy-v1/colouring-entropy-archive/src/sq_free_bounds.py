"""Certified lower bounds W(sq,q) >= lambda_{k+1}/lambda_k (k odd) from sq_free output.

Reads the hex Collatz-Wielandt brackets printed by sq_free.c and forms
lo(lambda_{k+1}) / hi(lambda_k) in exact rational arithmetic, rounded down to 12 decimals.
Usage: python3 sq_free_bounds.py results/sqfree/q4.txt [more files]
"""
import re, sys
from fractions import Fraction
from math import floor

def fhex(s):
    return Fraction(float.fromhex(s))

for path in sys.argv[1:]:
    lam, q = {}, None
    head = None
    for line in open(path):
        m = re.match(r"q=(\d+) k=(\d+) ", line)
        if m:
            head = (int(m.group(1)), int(m.group(2)))
            continue
        m = re.match(r"CW lo=(\S+) hi=(\S+) .* rounding_ok=(\d)", line)
        if m and head:
            assert m.group(3) == "1", (path, head)
            lo, hi = fhex(m.group(1)), fhex(m.group(2))
            assert lo <= hi
            q = head[0]
            lam[head[1]] = (lo, hi)
    for k in sorted(lam):
        if k % 2 == 1 and k + 1 in lam:
            r = lam[k + 1][0] / lam[k][1]
            d = Fraction(floor(r * 10**12), 10**12)
            print(f"q={q} k={k}: W >= lambda_{k+1}/lambda_{k} >= {float(d):.12f}  (exact floor {d.numerator}/{d.denominator})")
