"""Own float recomputation of the Newton points that chose x_c (referee, 2026-11-27).  No rigour; it only checks
how x_c was chosen.  Independent of bridges_per_post.dual_root: rho(x) is the largest |eigenvalue| (numpy) of
M(x) = sum_{W<=Wmax} A_W(x), A from the left renewal on the float DB values B; rho'(x) by a central difference of
rho(B + t dB) in t (first-order Taylor of B, |t| ~ 1e-7 x).
Usage: python3 newton_check.py [--wmax W] [--c C] FILE [FILE ...]   (prints x1 and x1*(1-C) as a hex double)
"""
import argparse
import numpy as np


def rho(B, Wmax, C):
    A = {}
    for W in range(1, Wmax + 1):
        a = B.get(W, np.zeros((C, C))).copy()
        for W1 in range(1, W):
            a -= A[W1] @ B.get(W - W1, np.zeros((C, C)))
        A[W] = a
    M = sum(A[W] for W in range(1, Wmax + 1))
    return max(abs(np.linalg.eigvals(M)))


ap = argparse.ArgumentParser()
ap.add_argument('files', nargs='+')
ap.add_argument('--wmax', type=int)
ap.add_argument('--c', type=float, default=2e-7)
a = ap.parse_args()
db, x = {}, None
for fn in a.files:
    for line in open(fn):
        t = line.split()
        if t and t[0] == 'XC':
            x = float.fromhex(t[1])
        elif t and t[0] == 'DB':
            db[(int(t[1]), int(t[2]), int(t[3]))] = (float(t[4]), float(t[5]))
C = 1 + max(max(i, j) for (i, _, j) in db)
Wmax = a.wmax or max(W for (_, W, _) in db)


def Bat(t):
    B = {}
    for (i, W, j), (b, d) in db.items():
        if W <= Wmax:
            B.setdefault(W, np.zeros((C, C)))[i, j] = b + t * d
    return B


r0 = rho(Bat(0.0), Wmax, C)
h = 1e-7 * x
dr = (rho(Bat(h), Wmax, C) - rho(Bat(-h), Wmax, C)) / (2 * h)
x1 = x - (r0 - 1) / dr
xc = x1 * (1 - a.c)
print(f'x={x!r} Wmax={Wmax} rho={r0:.15f} drho/dx={dr:.8g} newton x1={x1!r} 1/x1={1 / x1:.10f} '
      f'x1*(1-{a.c:g})={xc.hex()} 1/x={1 / xc:.10f}')
