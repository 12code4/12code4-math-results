"""Referee: evaluate the truncated expansion vector x(t) = sum_{j<=7} x_j t^j at t = 1/(2d)
EXACTLY and check M(2d) x <= Lambda_D(d) x and x > 0 (no crude bound). Uses pickle from k12.py."""
import sys, pickle
import numpy as np
from fractions import Fraction as Fr
from percert import rhs, PKL
S = pickle.load(open(PKL, 'rb'))
f, u, r, c, xs = S['f'], np.array(S['u'], dtype=object), S['r'], S['c'], S['xs']
n = len(f)
for d in map(int, sys.argv[1:]):
    q = 2 * d
    X = sum((xj * q ** (7 - j) for j, xj in enumerate(xs[:8])), np.zeros(n, dtype=object))  # = q^7 x(1/q)
    MX = np.zeros(n, dtype=object); np.add.at(MX, r, X[c]); MX = MX + (q - 2 * u) * X[f]
    L = rhs(d); N, D = L.numerator, L.denominator
    diff = MX * D - X * N
    ok = bool((diff <= 0).all()) and bool((X > 0).all())
    worst = max(diff) / (D * q ** 7)
    print(f"d={d}: x(1/2d)>0 and M x <= Lambda x exactly: {ok};  max (Mx-Lx)_s = {float(worst):.4g}", flush=True)
