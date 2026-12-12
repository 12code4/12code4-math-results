#!/usr/bin/env python3
"""Independent re-implementation (from the definitions in the paper)
of the computer-assisted part of Lemma C3 and of Corollary QB'.  Exact Fraction / integer arithmetic;
square roots are enclosed by integer square roots at scale 10^40 (lower and upper rational bounds).

Definitions used (as I read the note):
  Y = M/n, q_d = floor(M/d), sigma = ceil(sqrt(floor(Y) + 1)).
  admissible d: d = p*u, p = least prime of d, p <= u <= n-1 (so p <= every prime of u), d > Y (d*n > M),
                u <= q_d.
  gamma_d = largest proper divisor g of d (g = 1 allowed) with 2 g^2 <= M, and additionally 3 g^2 <= M if g = d/2.
  theta_d = gamma_d/d + (1 + gamma_d/d)/sigma.
  Q_d: theta_d < 1 and theta_d*(n - q_d + u - 1) <= u - 1.      slack := (u-1) - theta_d*(n - q_d + u - 1).
Analytic bounds (lower bounds for Phi, valid for every M >= R^2, R >= n, eps0 = sqrt(n)/R):
  2a: R*(1/sqrt3 - th*(1/sqrt3 + 1 - sqrt3/2)) - 1,   th = 1/2 + (3/2) eps0
  2b: R*(sqrt(2 th (1-th)) - th) - 1,                   th = 1/3 + (4/3) eps0
  for each prime 3 <= p < n:  max( II: R*(2 sqrt(th(1-th)/p) - th) - 1 ,  I: p - th*n - 1 ),  th = 1/p + (1+1/p) eps0
  R0(n) = least integer R >= n with all of these >= 0 (each is nondecreasing in R once >= 0).
Usage: python3 -I c3_check.py r0 NLO NHI          -> R0(n) table
       python3 -I c3_check.py qd NLO NHI [list]   -> exact Q_d at every M in [n^2, R0^2-1]; failing M interval, min slack
"""
import sys
from fractions import Fraction as F
from math import isqrt

S = 10 ** 40


def sq_lo(q):
    q = F(q)
    return F(isqrt(q.numerator * S * S // q.denominator), S)


def sq_hi(q):
    q = F(q)
    return F(isqrt(-(-q.numerator * S * S // q.denominator)) + 1, S)


def primes_upto(n):
    return [p for p in range(2, n + 1) if all(p % r for r in range(2, isqrt(p) + 1))]


def bounds_ok(n, R):
    """lower bounds of the four cases at integer R >= n; returns (ok, worst value, which)."""
    sn_hi = sq_hi(n)
    e_hi = sn_hi / R
    s3_lo, s3_hi = sq_lo(3), sq_hi(3)
    inv3_lo, inv3_hi = 1 / s3_hi, 1 / s3_lo
    out = []
    th = F(1, 2) + F(3, 2) * e_hi
    c1_hi = inv3_hi + 1 - s3_lo / 2
    # 2a needs 2/5 <= theta_bar < 1 (g decreasing up to R/sqrt3); otherwise the bound is not certified at this R
    out.append((R * (inv3_lo - th * c1_hi) - 1 if th < 1 else F(-1), '2a'))
    th = F(1, 3) + F(4, 3) * e_hi
    # 2b monotonicity needs theta_bar < (3+sqrt3)/6; use the rational 39/50 < 0.7886
    out.append((R * (sq_lo(2 * th * (1 - th)) - th) - 1 if th < F(39, 50) else F(-1), '2b'))
    for p in primes_upto(n - 1):
        if p < 3:
            continue
        th = F(1, p) + (1 + F(1, p)) * e_hi
        # Case II needs theta_bar < 3/4 (h decreasing); otherwise not certified at this R
        b2 = R * (2 * sq_lo(th * (1 - th) / p) - th) - 1 if th < F(3, 4) else F(-1)
        b1 = p - th * n - 1
        out.append((max(b2, b1), f'p={p}:' + ('II' if b2 >= b1 else 'I')))
    w = min(out, key=lambda t: t[0])
    return w[0] >= 0, w


def R0(n):
    R = n
    while True:
        ok, w = bounds_ok(n, R)
        if ok:
            return R, w
        R += 1


def lpf(m):
    for p in range(2, isqrt(m) + 1):
        if m % p == 0:
            return p
    return m


def gamma(d, M):
    best = 1
    for g in range(1, d):
        if d % g == 0 and 2 * g * g <= M and not (2 * g == d and 3 * g * g > M):
            best = g
    return best


def admissible(n, M):
    for u in range(2, n):
        pu = lpf(u)
        for p in primes_upto(pu):
            d = p * u
            if d * n > M and u <= M // d:
                yield d, p, u


def slack(n, M, d, u):
    q = M // d
    sig = isqrt(M // n + 1)
    if sig * sig < M // n + 1:
        sig += 1
    rho = F(gamma(d, M), d)
    th = rho + (1 + rho) / sig
    return th < 1, (u - 1) - th * (n - q + u - 1)


if __name__ == '__main__':
    mode = sys.argv[1]
    lo, hi = int(sys.argv[2]), int(sys.argv[3])
    if mode == 'r0':
        for n in range(lo, hi + 1):
            R, w = R0(n)
            print(f"n={n} R0={R} R0/n={R/n:.4f} binding bound at R0: {w[1]} value {float(w[0]):.5f}", flush=True)
    elif mode == 'qd':
        for n in range(lo, hi + 1):
            R, _ = R0(n)
            fails = []
            mins = None
            for M in range(n * n, R * R):
                for d, p, u in admissible(n, M):
                    ok, s = slack(n, M, d, u)
                    if not ok or s < 0:
                        fails.append((M, d))
                    if mins is None or s < mins[0]:
                        mins = (s, M, d)
            fm = sorted(set(M for M, d in fails))
            fd = sorted(set(d for M, d in fails))
            interval = (fm == list(range(n * n, fm[-1] + 1))) if fm else None
            M1 = (fm[-1] + 1) if fm else n * n
            print(f"n={n} R0={R} M checked=[{n*n},{R*R-1}] ({R*R-n*n} values); failing M: {len(fm)}"
                  + (f" in [{fm[0]},{fm[-1]}] interval-from-n^2={interval}" if fm else "")
                  + f"; failing d: {fd}; M1={M1}; min slack {mins[0] if mins else None} ({float(mins[0]) if mins else ''}) at M={mins[1] if mins else ''}, d={mins[2] if mins else ''}",
                  flush=True)
