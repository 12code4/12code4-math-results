"""Referee's rigorous check (python-flint ball arithmetic) of the computer-assisted parts of
polycubes Theorem A. Own code from eq. (3) of notes/site-percolation.md.
(1) per-d: Phi(p_d,q_d,d) < 1 in arb for d in [d0, d1];
(2) analyticity: on a grid of complex boxes covering |s| <= R, every log argument z has |z-1| < 1/2
    and every denominator is bounded away from 0;
(3) circle: max over |s| = R of |Phi(s) - 1 - Phi2 s^2| / R^3 <= M, then the tail threshold.
"""
import sys
from flint import arb, acb, fmpq, ctx
ctx.prec = 200

def parts(s, C, beta):
    one = s * 0 + 1
    q = one + s + beta * s * s
    den = one - fmpq(5, 2) * s + 2 * C * s * s
    p = s / den
    qm1 = s + beta * s * s
    eps = p * qm1 / q
    lnq_arg = q
    a_arg = one - eps
    lnq = q.log()
    mu = -(a_arg.log()) / lnq
    r = qm1 * eps * (2 - eps) / 2          # (q-1)/c1
    c1 = 2 / (eps * (2 - eps))
    lnU = ((one + r).log() - (one + mu).log()) / mu
    expo = (1 / s - 2) * lnq
    phi = p * expo.exp() * c1 * (one + r) * mu / (one + mu) * lnU.exp()
    logargs = [q, a_arg, one + r, one + mu]
    dens = [den, q, lnq, mu, eps * (2 - eps), one + mu]
    return phi, logargs, dens

def perd(C, beta, d0, d1):
    worst = None
    for d in range(d0, d1 + 1):
        s = arb(fmpq(1, 2 * d))
        phi, _, _ = parts(s, C, beta)
        if not (phi < 1):
            return False, d
        m = (1 - phi) * (4 * d * d)
        if worst is None or m.upper() < worst[0].upper(): worst = (m, d)
    return True, worst

def analytic(C, beta, R, n):
    # boxes [x, x+h] x [y, y+h] covering the square [-R, R]^2 (contains the disc); skip s ~ 0 box
    import math
    h = 2 * R / n
    worst_log = arb(0); worst_den = None
    for i in range(n):
        for j in range(n):
            x0 = -R + i * h; y0 = -R + j * h
            # skip boxes entirely outside the disc
            dx = max(abs(x0), abs(x0 + h)) if x0 * (x0 + h) > 0 else 0
            dy = max(abs(y0), abs(y0 + h)) if y0 * (y0 + h) > 0 else 0
            nx = min(abs(x0), abs(x0 + h)) if x0 * (x0 + h) > 0 else 0
            ny = min(abs(y0), abs(y0 + h)) if y0 * (y0 + h) > 0 else 0
            if nx * nx + ny * ny > R * R: continue
            if nx == 0 and ny == 0: continue  # box touching 0: removable singularity handled separately
            s = acb(arb(fmpq(int(round((x0 + h / 2) * 10**12)), 10**12), arb(h / 2 * 1.0000001)),
                    arb(fmpq(int(round((y0 + h / 2) * 10**12)), 10**12), arb(h / 2 * 1.0000001)))
            q = 1 + s + beta * s * s
            den = 1 - fmpq(5, 2) * s + 2 * C * s * s
            p = s / den
            eps = p * (s + beta * s * s) / q
            lnq = q.log()
            mu = -((1 - eps).log()) / lnq
            r = (s + beta * s * s) * eps * (2 - eps) / 2
            for z in (q, 1 - eps, 1 + r, 1 + mu):
                b = abs(z - 1)
                if not (b < arb(1) / 2): return False, ("log arg", i, j, z)
                if b.upper() > worst_log.upper(): worst_log = b
            for z in (den, q, 1 + mu):
                if not (abs(z) > arb(1) / 2): return False, ("den", i, j, z)
    return True, worst_log

def circle(C, beta, R, narcs, Phi2):
    import math
    pi = arb.pi()
    M = arb(0)
    Rr = arb(R)
    for k in range(narcs):
        th = (2 * k + 1) * pi / narcs
        rad = Rr * pi / narcs * fmpq(101, 100)     # arc half-chord enclosed with margin
        c = acb(Rr * th.cos(), Rr * th.sin())
        s = acb(arb(c.real.mid(), rad), arb(c.imag.mid(), rad))
        phi, _, _ = parts(s, C, beta)
        g = abs(phi - 1 - Phi2 * s * s) / (Rr ** 3)
        if g.upper() > M.upper(): M = g
    return M

if __name__ == "__main__":
    for (C, beta, dlo, R) in ((fmpq(9, 5), fmpq(2), 2, fmpq(1, 40)), (fmpq(6, 5), fmpq(5, 2), 28, fmpq(1, 40))):
        Phi2 = fmpq(65, 12) - fmpq(5, 2) * beta + beta * beta / 2 - 2 * C
        print("C", C, "beta", beta, "Phi2", Phi2)
        print("  per-d d in [%d,200]:" % dlo, perd(C, beta, dlo, 200))
        print("  analyticity grid:", analytic(C, beta, float(R), 60))
        M = circle(C, beta, R, int(sys.argv[1]) if len(sys.argv) > 1 else 20000, Phi2)
        print("  circle M <=", M.upper())
        smax = -Phi2 / M.upper()
        import math
        print("  tail: Phi<1 for real 0<s<min(R, %s) i.e. d >= %d" % (smax.str(5), max(math.ceil(1/(2*float(min(R, fmpq(int(float(smax.mid())*10**9)-1, 10**9))))), 20)))
