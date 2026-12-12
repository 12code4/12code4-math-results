"""Circle bound: M = max over |s| = R of |Phi(s) - (1 + T2 s^2)| / R^3, by ball arithmetic on arcs.
Usage: python3 circle.py C beta R narcs T2
"""
import sys, time
from flint import arb, acb, fmpq, ctx
from analytic import phi_an
ctx.prec = 128

def frac(x):
    return fmpq(*map(int, x.split('/'))) if '/' in x else fmpq(int(x))

def circle(C, beta, R, narcs, T2):
    Rr = arb(R); pi = arb.pi(); best = arb(0)
    for j in range(narcs):
        th = (2 * j + 1) * pi / narcs
        rad = (Rr * pi / narcs).upper()
        sb = acb(arb((Rr * th.cos()).mid(), rad), arb((Rr * th.sin()).mid(), rad))
        # ball contains the arc: |R e^{ix} - R e^{i th}| <= R |x - th| <= R pi/n, and mid rounding
        # error is absorbed: the true midpoint differs from .mid() by < 1e-35, far below rad.
        v = phi_an(sb, C, beta)
        g = abs(v - 1 - acb(T2) * sb * sb) / Rr ** 3
        u = arb(g.upper())
        if not u.is_finite():
            raise SystemExit(f"non-finite on arc {j}")
        if u > best:
            best = u
    return best

if __name__ == "__main__":
    C, beta, R, T2 = frac(sys.argv[1]), frac(sys.argv[2]), frac(sys.argv[3]), frac(sys.argv[5])
    n = int(sys.argv[4]); t0 = time.time()
    M = circle(C, beta, R, n, T2)
    print(f"C={C} beta={beta} R={R} arcs={n}: M <= {M.str(8)}  ({time.time()-t0:.1f}s)")
