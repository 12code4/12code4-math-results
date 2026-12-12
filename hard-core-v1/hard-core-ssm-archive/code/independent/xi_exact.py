#!/usr/bin/env python3
"""Independent exact-rational upper bounds for xi_q(k), k = 1, 2, 3 (hard-core model, SSSY-type factor).

xi_q(k) = k^(q-1) * sup_{t in (0,1)} f(t)^(q/2),  f(t) = t*F/(1+F),  F = lam*(1-t)^k.

Method (no floating point in the proof):
  h = log f, h'(t) = 1/t - k/((1-t)(1+F)), so sign h' = sign g(t) with
  g(t) = (1-t)(1+lam(1-t)^k) - k t, strictly decreasing on (0,1), g(0) > 0 > g(1).
  Bisection with exact rationals on dyadic t brackets the unique root t* in [tl, th];
  f is increasing on (0, t*] and decreasing on [t*, 1), so
  sup f = f(t*) <= U := th * G(lam (1-tl)^k)   (f's two factors are monotone).
  Then xi(k) <= P/2^40  <=  k^(q-1) U^(q/2) <= P/2^40
  <=> k^6118 * U^8059 <= (P/2^40)^10000      (q = 8059/5000, q-1 = 3059/5000, q/2 = 8059/10000),
  checked with exact integers.
Usage: python3 xi_exact.py
"""
from fractions import Fraction as Fr
import math, time

Q_NUM, Q_DEN = 8059, 5000
BITS = 80

def bracket(lam, k):
    g = lambda t: (1 - t) * (1 + lam * (1 - t) ** k) - k * t
    lo, hi = 0, 1 << BITS  # t = m / 2^BITS
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if g(Fr(mid, 1 << BITS)) > 0:
            lo = mid
        else:
            hi = mid
    tl, th = Fr(lo, 1 << BITS), Fr(hi, 1 << BITS)
    assert g(tl) > 0 and g(th) < 0
    return tl, th

def check(lam, k, P):
    tl, th = bracket(lam, k)
    F = lam * (1 - tl) ** k
    U = th * F / (1 + F)
    # k^6118 * (Un/Ud)^8059 <= P^10000 / 2^400000
    Un, Ud = U.numerator, U.denominator
    lhs = pow(k, 6118) * pow(Un, 8059) << 400000
    rhs = pow(P, 10000) * pow(Ud, 8059)
    ok = lhs <= rhs
    # float diagnostics (not part of the proof)
    q = Q_NUM / Q_DEN
    xi_f = k ** (q - 1) * float(U) ** (q / 2)
    return ok, float(tl), xi_f

def main():
    cases = {
        "k=22 lam=1269/500": (Fr(1269, 500), [423153783907, 451225629955, 451249194180]),
        "k=24 lam=509/200": (Fr(509, 200), [423653185879, 451804780486, 451848427624]),
        "k=26 lam=51/20": (Fr(51, 20), [424009119343, 452308086358, 452366100622]),
        "control lam=2.545 (k=24 P's)": (Fr(509, 200), [423653185879, 451804780486, 451848427624]),
    }
    for name, (lam, Ps) in cases.items():
        if name.startswith("control"):
            continue
        for k in (1, 2, 3):
            t0 = time.time()
            ok, ts, xi_f = check(lam, k, Ps[k - 1])
            Pf = Ps[k - 1] / 2 ** 40
            print(f"{name}: k={k} t*~{ts:.12f} xi<=~{xi_f:.15f} P/2^40={Pf:.15f} "
                  f"rel.slack={(Pf - xi_f) / Pf:.3e} exact-check={'PASS' if ok else 'FAIL'} ({time.time() - t0:.1f}s)")
    # monotonicity info: xi(1) < xi(2) < xi(3) < xi(4)?  (float, diagnostics only)
    q = Q_NUM / Q_DEN
    for lam in (Fr(1269, 500), Fr(509, 200), Fr(51, 20)):
        vals = []
        for k in range(1, 6):
            tl, th = bracket(lam, k)
            F = lam * (1 - th) ** k
            vals.append(k ** (q - 1) * float(th * F / (1 + F)) ** (q / 2))
        print(f"lam={float(lam)}: xi(1..5) ~ " + " ".join(f"{v:.12f}" for v in vals))

if __name__ == "__main__":
    main()
