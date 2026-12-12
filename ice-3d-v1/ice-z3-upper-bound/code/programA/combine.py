"""Combine per-sector certificates from ice_sec (sectors p = 0..S/2; sectors S-p are
covered by the complement symmetry T(~a,~b) = T(a,b)) into one certified bound
W <= rho(T_{m,k})^(1/(mk)), exact rational check.  Usage: combine.py DIR"""
import sys, re, glob
from fractions import Fraction
from decimal import Decimal, getcontext, ROUND_CEILING
d = sys.argv[1]
best = None; seen = set(); m = k = None
for fn in sorted(glob.glob(d + "/out_p*.txt")):
    t = open(fn).read()
    mm, kk, p = map(int, re.search(r"m=(\d+) k=(\d+) p=(\d+)", t).groups())
    m, k = mm, kk
    B = Fraction(float.fromhex(re.search(r"CW_UPPER_HEX (\S+)", t).group(1)))
    seen.add(p)
    if best is None or B > best[0]: best = (B, p)
S = m * k
missing = [p for p in range(S // 2 + 1) if p not in seen]
assert not missing, f"missing sectors {missing}"
B, p = best
getcontext().prec = 50
D = (Decimal(B.numerator) / Decimal(B.denominator)) ** (Decimal(1) / S)
D = D.quantize(Decimal("1e-10"), rounding=ROUND_CEILING)
q = Fraction(D); step = Fraction(1, 10**10)
while q ** S < B: q += step
while (q - step) ** S >= B: q -= step
assert q ** S >= B
print(f"{m}x{k}: sectors 0..{S//2} certified (rest by complement); top sector p={p}; "
      f"rho <= {float(B)!r} ({B.numerator}/{B.denominator}); W <= {Decimal(q.numerator)/Decimal(q.denominator)}")
