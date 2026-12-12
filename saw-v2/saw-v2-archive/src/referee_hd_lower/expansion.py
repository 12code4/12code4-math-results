"""Interpolate N_n(d) as polynomials in d, check Ihara identity at series level,
and expand loop weights W = sum_n N_n z^n (z=1/(2d-1)) in t = 1/(2d)."""
import sympy as sp
from counts import all_counts
NMAX = 12
D = sp.Symbol('d'); t = sp.Symbol('t')
data = {d: all_counts(d, NMAX) for d in range(3, 3 + 9)}   # d=3..11
polys = {}
for k in data[3]:
    polys[k] = []
    for n in range(NMAX + 1):
        pts = [(d, data[d][k][n]) for d in range(3, 3 + 8)]
        P = sp.expand(sp.interpolate(pts, D))
        # check on extra point d=11
        assert P.subs(D, 11) == data[11][k][n], (k, n)
        assert sp.degree(P, D) <= n // 2 if P != 0 else True
        polys[k].append(P)
for k, ps in polys.items():
    print(k, [sp.factor(p) for p in ps[4:11:2]])

# Ihara identity at series level: sum L_n z^n == (1-z^2)/(1+(2d-1)z^2) * C0(z/(1+(2d-1)z^2))
z = sp.Symbol('z')
for d in (3, 4, 7):
    # SRW closed walk counts a_n via (sum_k x^k/k!^2)^d
    x = sp.Symbol('x')
    s = sp.series(sum(x**k / sp.factorial(k)**2 for k in range(NMAX)) ** d, x, 0, NMAX // 2 + 1).removeO()
    C0 = sum(sp.factorial(2 * m) * s.coeff(x, m) * z**(2 * m) for m in range(NMAX // 2 + 1))
    zp = z / (1 + (2 * d - 1) * z**2)
    rhs = sp.series((1 - z**2) / (1 + (2 * d - 1) * z**2) * C0.subs(z, zp), z, 0, NMAX + 1).removeO()
    lhs = sum(all_counts(d, NMAX)['L'][n] * z**n for n in range(NMAX + 1))
    assert sp.expand(rhs - lhs) == 0, d
print('Ihara series identity ok through z^%d for d=3,4,7' % NMAX)

# expansion in t: d = 1/(2t), z = 1/(2d-1) = t/(1-t)
W = {}
for k, ps in polys.items():
    expr = sum(ps[n].subs(D, 1 / (2 * t)) * (t / (1 - t))**n for n in range(NMAX + 1))
    W[k] = sp.series(expr, t, 0, 6).removeO()
    print(k, sp.expand(W[k]))
g = W['TT_-x']
mu = sp.series((1 / t - 1) / g, t, 0, 4)
print('(2d-1)/W_TT(-x) =', mu)
sq = sp.series(sp.sqrt(W['ST'] * W['TS']), t, 0, 6)
print('sqrt(W_ST W_TS) =', sq)
