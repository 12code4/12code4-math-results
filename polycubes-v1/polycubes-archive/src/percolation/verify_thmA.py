"""Runs every computer-assisted step of Theorem A and Corollary B. ~1 min.
  python3 verify_thmA.py
"""
import time
from flint import arb, fmpq, ctx
from thmA import perd, series, phi_real
from circle import circle
from series2 import coeffs as coeffs2

def tail(C, beta, R, narcs, label):
    co = series(C, beta)
    print(f"[{label}] exact Taylor coefficients of Phi(s) (sympy): {co}")
    co2 = coeffs2(C, beta)
    print(f"[{label}] second computation (fmpq_series, analytic form): {co2}")
    assert [fmpq(int(c.p), int(c.q)) for c in co] == list(co2)[:len(co)]
    assert co[0] == 1 and co[1] == 0 and co[2] < 0
    T2 = fmpq(int(co[2].p), int(co[2].q))
    M = circle(C, beta, R, narcs, T2)
    print(f"[{label}] circle |s| = {R}, {narcs} arcs: M <= {M.str(8)}")
    # Phi(s) <= 1 + T2 s^2 + M s^3 < 1 for 0 < s < min(R, -T2/M)
    smax = min(arb(R), -arb(T2) / M)
    d0 = int((1 / (2 * smax)).upper().floor().unique_fmpz()) + 1
    print(f"[{label}] tail: Phi(1/(2d)) < 1 for every d >= {d0}")
    return d0

def corollaryB(d0, d1):
    # f(r) = (1+r)^(1+r) / r^r increasing; claim f(2d - 7/2 + 8/(5d)) > (2d-3)e + 3e/(2d)
    e = arb(1).exp()
    for d in range(d0, d1 + 1):
        r = arb(2 * d) - fmpq(7, 2) + fmpq(8, 5 * d)
        f = ((1 + r) * (1 + r).log() - r * r.log()).exp()
        L = (2 * d - 3) * e + 3 * e / (2 * d)
        assert f > L, d
    print(f"[B] f(2d-7/2+8/(5d)) > (2d-3)e+3e/(2d) for d in [{d0},{d1}] (ball arithmetic); d >= 12 by hand")

if __name__ == "__main__":
    ctx.prec = 256
    t0 = time.time()
    # (i) C = 9/5, beta = 2, every d >= 2
    dA = tail(fmpq(9, 5), fmpq(2), fmpq(1, 40), 128000, "A(i)")
    assert perd(fmpq(9, 5), fmpq(2), 2, max(dA, 200), verbose=False)
    # (ii) C = 6/5, beta = 5/2, d >= 28
    dB = tail(fmpq(6, 5), fmpq(5, 2), fmpq(1, 40), 128000, "A(ii)")
    assert perd(fmpq(6, 5), fmpq(5, 2), 28, max(dB, 200), verbose=False)
    corollaryB(2, 40)
    print(f"ALL CHECKS PASSED ({time.time()-t0:.0f}s)")
