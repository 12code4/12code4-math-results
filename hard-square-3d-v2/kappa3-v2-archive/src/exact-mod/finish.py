"""Exact finish of ringcert's candidate list.

Each candidate line: index W V r~   with W = (M M^T V)_index exact, V = v*2^K exact.
ringcert writes every s whose double-precision ratio r~_s is >= (running max)*(1-1e-12);
since |r~_s/r_s - 1| < 2^-51 for every s, the true argmax is always written
(r~_argmax >= r~_max*(1-3*2^-51)).  Here: exact max over the candidates.
usage: python3 finish.py cand_file N_exponent [bound_digits=14374412710 bound_scale=10]
"""
import sys
from fractions import Fraction
from decimal import Decimal, getcontext

getcontext().prec = 60
cands = []
for line in open(sys.argv[1]):
    i, W, V, r = line.split()
    cands.append((int(i), int(W), int(V), float(r)))
rmax = max(c[3] for c in cands)
keep = [c for c in cands if c[3] >= rmax * (1 - 1e-12)]
best = max(keep, key=lambda c: Fraction(c[1], c[2]))
R = Fraction(best[1], best[2])
ties = [c[0] for c in keep if Fraction(c[1], c[2]) == R]
print(f"candidates in file: {len(cands)}, within 1e-12 of max: {len(keep)}")
print(f"argmax index (all ties): {ties}")
print(f"R = {R.numerator}/{R.denominator}")
print(f"R ~ {Decimal(R.numerator) / Decimal(R.denominator)}")
if len(sys.argv) > 2:
    e = int(sys.argv[2])
    digits = int(sys.argv[3]) if len(sys.argv) > 3 else 14374412710
    scale = int(sys.argv[4]) if len(sys.argv) > 4 else 10
    lhs = digits ** e                      # (digits/10^scale)^e >= R  <=>  digits^e * den >= num * 10^(scale*e)
    ok = lhs * R.denominator >= R.numerator * 10 ** (scale * e)
    print(f"({digits}e-{scale})^{e} >= R : {ok}")
    # R^(1/e) to 15 digits
    x = Decimal(R.numerator) / Decimal(R.denominator)
    print(f"R^(1/{e}) ~ {x ** (Decimal(1) / Decimal(e))}")
