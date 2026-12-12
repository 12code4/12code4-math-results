"""Outward-rounded root: given a rigorous upper bound L (a double, read exactly) on lambda(MM^T)
and N, print the smallest decimal d with `digits` places such that d^(2N) >= L (exact integers),
so kappa_3 <= d rigorously."""
import sys
from fractions import Fraction
L = Fraction(float(sys.argv[1])) if 'e' in sys.argv[1] or '.' in sys.argv[1] else Fraction(int(sys.argv[1]))
N = int(sys.argv[2]); digits = int(sys.argv[3]) if len(sys.argv) > 3 else 10
e = 2 * N; S = 10 ** digits
lo, hi = S, 2 * S              # kappa in [1,2]
assert Fraction(hi, S) ** e >= L
while hi - lo > 1:             # invariant: (hi/S)^e >= L
    mid = (lo + hi) // 2
    if Fraction(mid, S) ** e >= L: hi = mid
    else: lo = mid
print(f"kappa_3 <= {hi / S:.{digits}f}  (exact check: ({hi}/10^{digits})^{e} >= L)")
