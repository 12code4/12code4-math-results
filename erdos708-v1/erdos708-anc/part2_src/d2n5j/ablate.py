# Diagnostic only (floats, not certified): which ingredient of Lemma J moves the D2n5 threshold.
#  full : note's C1J.   noR : unit terms with r < omega' Lambda* (old), i.e. nu(1 - d xi) -> om.
#  noVV : V-V gcd part bounded by Y54 as (k+2)/2 (old), the 0.8 n y_m term dropped.
import sys
from fractions import Fraction as F
from d2n5j_A import C2h, LAMS
TG = [i / 100 for i in range(120, 401)]
def par(n, c):
    M = c * n * n; km = n + 3; sig = (M / km) ** .5; X = M ** (-1 / 3)
    eta = min(1 / sig, X / (1 - X)); om = min(((1 + 1 / sig) / M) ** (1 / 3), 1 / (M ** (1 / 3) - 1)); A = 1 + eta
    return M, km, A, om, min(om, A * X)
def f(n, c, x, k, mode):
    M, km, A, om, nu = par(n, c); tau = M / (2 * n); ym = 2 * M / (2 * n - 1); d = ym - 2; xi = x / k; u = 1 - d * xi
    if mode == 'noR': unit = (om + xi) * (om + 2 * xi)
    else: unit = (nu * u + xi) * (nu * u + 2 * xi)
    vv = 0.8 * n * ym * xi * xi if mode != 'noVV' else 0
    extra = 0 if mode != 'noVV' else (k + 2) / 2 * xi * xi
    return k * (xi + unit + (A * u * (A * u + (2 * ym - tau) * xi) + vv) / (2 * n) + extra)
def c1(n, c, T, mode):
    M = c * n * n; km = n + 3; klo = max(1.6 * M / (2 * n - 1) - 2, M / (2 * n - 1))
    return max(f(n, c, j / (200 * T), k, mode) for j in range(201) for k in (klo, km)) < 1
def ok(n, c, mode):
    for T in TG:
        if c1(n, c, T, mode):
            return any(C2h(n, F(c).limit_denominator(1000), F(T).limit_denominator(1000), l) is True for l in LAMS)
    return False
for mode in ('full', 'noR', 'noVV'):
    for c in (0.99, 0.77):
        last = None
        for n in range(150, 1400, 1):
            if not ok(n, c, mode): last = n
        print(mode, c, 'last failing n (n in 150..1399):', last, flush=True)
