"""recheck3: coarse-grid certificates.

Naive rounding of y to denominator Q fails for Q=10^6 (see certify.py output): the
best possible relative slack is 1 - x0/x_c ~ 4.8e-6 and the smallest y_v is ~0.033,
so the slack per coordinate is ~1.6e-7 < 1/Q.  Instead search the grid directly:
iterate the monotone, rounded-UP map  T(z) = ceil_Q( x0 * F(z) )  from z = 0.  If the
sequence stabilises at z = T(z), then z >= x0 F(z) exactly, i.e. z is a certificate on
the 1/Q grid.  The final verification is exact (Fractions).
usage: python3 coarse.py system.txt Q [Q ...]
"""
import sys, time, math
from fractions import Fraction
import numpy as np
from system import load

nvar, eqs = load(sys.argv[1])
x0 = Fraction(10000, 56859)
rows = [(v, c, rest) for v, eq in enumerate(eqs) for c, rest in eq]
D = max(len(r) for _, _, r in rows)
IDX = np.array([list(r) + [nvar] * (D - len(r)) for _, _, r in rows])   # pad with a "1" slot
LHS = np.array([v for v, _, _ in rows]); COEF = np.array([c for _, c, _ in rows], dtype=float)

def Ff(z):
    zz = np.append(z, 1.0)
    return np.bincount(LHS, weights=COEF * np.prod(zz[IDX], axis=1), minlength=nvar)

def exact_ok(a, Q):
    y = [Fraction(int(t), Q) for t in a]
    worst = None
    for v, eq in enumerate(eqs):
        s = sum(c * math.prod(y[u] for u in rest) for c, rest in eq)
        sl = 1 - x0 * s / y[v]
        worst = sl if worst is None or sl < worst else worst
        if sl < 0: return False, sl
    return True, worst

for Q in map(int, sys.argv[2:]):
    t0 = time.time()
    z = np.zeros(nvar); xf = 10000 / 56859
    it = 0
    while True:
        it += 1
        nz = np.ceil(Q * xf * Ff(z / Q) * (1 + 1e-12))
        if np.array_equal(nz, z): break
        if nz.max() > 1e3 * Q or it > 2_000_000:
            z = None; break
        z = nz
    if z is None:
        print(f"Q={Q}: rounded-up iteration diverged (no grid certificate found)", flush=True); continue
    ok, worst = exact_ok(z, Q)
    print(f"Q={Q}: fixed point after {it} iterations; y_root = {z[0]/Q}; min y = {z.min()/Q}; "
          f"exact check {'PASS' if ok else 'FAIL'}, min relative slack {float(worst):.3e}  ({time.time()-t0:.1f}s)", flush=True)
    if ok:
        with open(f'certificate_Q{Q}.txt', 'w') as f:
            f.write(f"# x0 = 10000/56859 ; y_v = a_v / {Q}\n")
            for v, t in enumerate(z): f.write(f"{v} {int(t)}\n")
