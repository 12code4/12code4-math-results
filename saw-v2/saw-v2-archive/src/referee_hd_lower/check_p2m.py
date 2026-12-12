"""Numerical check of p_2m(0) <= m!/d^m and p_2m(0) <= 2 (pi d/(16 m))^{d/2}."""
import math
from bounds import srw_return_probs
worst1 = worst2 = 0.0
for d in range(3, 21):
    p = srw_return_probs(d, 300)
    for m in range(1, 301):
        lb1 = math.lgamma(m + 1) - m * math.log(d)
        b1 = math.exp(lb1) if lb1 < 700 else float("inf")
        b2 = 2 * (math.pi * d / (16 * m)) ** (d / 2)
        worst1 = max(worst1, float(p[m]) / b1); worst2 = max(worst2, float(p[m]) / b2)
print('max p/(m!/d^m) =', worst1, ' max p/(2(pi d/16m)^{d/2}) =', worst2, '(d=3..20, m<=300)')
