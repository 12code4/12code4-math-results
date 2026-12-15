#!/usr/bin/env python3
"""supcert_tables.py -- rigorous tables for the Lemma D certificate of Theorem W
(notes/sup-potential-z3.md, hard-core Z^3 push, 2026-12-12).

Usage:  python3 supcert_tables.py P Q OUT [--rstep 12] [--cstep 14]
        lambda = P/Q (exact rational), L = log(1+lambda).

Ball arithmetic: python-flint (arb), 192-bit working precision.  Every table value is the UPPER endpoint of an
arb ball that provably contains an upper bound of the true value, converted to an exact rational and rounded UP
to an integer multiple of 2^-48.  Grid points are exact dyadics.

------------------------------------------------------------------------------------------------------------
Functions.   h(u) = sqrt(1-e^-u)  (concave, increasing on [0,inf)),   g(U) = sqrt(G(lam e^-U)) = sqrt(lam/(e^U+lam)).
  H(r)     = max_{u in [0,L]} (h(u) - r u)       r >= 0.  Nonincreasing and CONVEX in r (max of affine functions of r).
  Gamma(c) = sup_{U >= 0} g(U)(U + c)            c >= 0.  Nondecreasing and CONVEX in c (sup of affine functions of c).

H table.  Grid R_0 = 0, R_1 = 2^20, R_{i+1} = R_i + floor(R_i / 2^rstep) (exact integer recurrence), r_i = R_i/2^40,
  up to the first R_i >= 2^60 (r = 2^20).  Value Hv[i] >= 2^48 H(r_i).
  Upper bound at one point r (exact rational): phi(u) = h(u) - r u is concave on [0,inf) (h'' < 0), so for ANY
  u0 > 0 the tangent line majorises phi on [0,inf) ⊇ [0,L]:  phi(u) <= phi(u0) + phi'(u0)(u - u0), and the max of
  an affine function on [0,L] is at an endpoint, hence
      H(r) <= phi(u0) + max( -phi'(u0) u0 , phi'(u0)(L - u0) ),          phi'(u) = e^-u / (2 h(u)) - r.
  u0 is the midpoint (an exact dyadic) of the 192-bit ball for the closed-form maximiser u* = -log y,
  y = 2r(sqrt(r^2+1)-r) = 2r/(sqrt(r^2+1)+r), replaced by mid(L) if it exceeds L; then phi'(u0) ~ 2^-150 and the
  bound is tight to far below 2^-48 (a float u0 is NOT enough: for r ~ 1e3, |phi''| ~ 1e10 and the loss
  phi'(u0)(L-u0) would be ~1e-7).
  Linear region: if r <= h'(L) = 1/(2 sqrt(lam(1+lam))) (checked rigorously in arb) then phi' >= 0 on [0,L]
  (h' decreasing) and H(r) = h(L) - rL = sqrt(lam/(1+lam)) - r L exactly (used then, ball upper endpoint).  In
  particular Hv[0] >= 2^48 H(0) = 2^48 sqrt(lam/(1+lam)).
  Beyond the grid (r >= r_last): H(r) <= 1/(4r), because 1-e^-u <= u gives h(u) <= sqrt(u), and
  max_u (sqrt(u) - r u) = 1/(4r).  (The checker uses min(Hv[last], ceil(2^86/R)).)
  Post-processing: prefix minimum Hv[i] := min_{k<=i} Hv[k] (valid: H(r_i) <= H(r_k) <= Hv[k]/2^48 for k <= i).
  Between grid points the checker uses the CHORD of the table: valid since H is convex and the chord of upper
  bounds dominates the chord of H, which dominates H on the interval.

Gamma table.  Grid c_j = j / 2^cstep, j = 0..J, J = smallest j with c_J >= 2(1+lam).  Value Gv[j] >= 2^48 Gamma(c_j).
  psi(U) = g(U)(U+c) is log-concave: l(U) = log psi = (1/2)log lam - (1/2)log(e^U+lam) + log(U+c), with
  l'(U) = 1/(U+c) - (1/2) e^U/(e^U+lam) strictly decreasing.
  * If c >= 2(1+lam) then l'(0) <= 0, so psi is maximal at U = 0 and Gamma(c) = c sqrt(lam/(1+lam)) EXACTLY.
    This is also the tail formula beyond the grid (the checker uses Gamma(c) <= c * G0 / 2^48, G0 below).
  * Else take U0 > 0 (float root of l', an exact dyadic), nudged right until the arb ball of s = l'(U0) is <= 0.
    Concavity of l on [0,inf): l(U) <= l(U0) + s(U - U0) <= l(U0) - s U0 for all U >= 0 (s <= 0), so
        Gamma(c) <= psi(U0) exp(-s U0)   (the unbounded tail U -> inf is covered because s <= 0).
  Post-processing: suffix minimum Gv[j] := min_{k>=j} Gv[k] (valid: Gamma(c_j) <= Gamma(c_k) for k >= j).
  Between grid points the checker uses the chord (Gamma convex).
  G0 = ceil(2^48 sqrt(lam/(1+lam))) >= 2^48 g(0).

Output (little-endian, all u64 unless stated):
  magic b"SUPCERT1", P, Q, HS=48, RF=40, nH, R[nH], Hv[nH], CS=cstep, nG, Gv[nG], G0
"""
import sys, struct, math
from fractions import Fraction
import flint
from flint import arb

flint.ctx.prec = 192
HS, RF = 48, 40


def ub_frac(x):
    """Exact rational upper endpoint of an arb ball."""
    m, e = x.mid().man_exp()
    rm, re = x.rad().mid().man_exp()
    m, e, rm, re = int(m), int(e), int(rm), int(re)
    v = Fraction(m) * (Fraction(2) ** e) + Fraction(rm) * (Fraction(2) ** re)
    return v


def ceil_scaled(x, sh):
    v = ub_frac(x) * (1 << sh)
    return -((-v.numerator) // v.denominator)


def exact_arb(fr):
    """arb ball containing the rational fr exactly (dyadic -> exact, otherwise a tight ball)."""
    return arb(fr.numerator) / arb(fr.denominator)


def main():
    P, Q, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    rstep = 12; cstep = 14
    a = sys.argv[4:]
    for i in range(len(a)):
        if a[i] == '--rstep': rstep = int(a[i + 1])
        if a[i] == '--cstep': cstep = int(a[i + 1])
    lam = arb(P) / arb(Q)
    L = (1 + lam).log()
    lamf = P / Q; Lf = math.log1p(lamf)
    g0 = (lam / (1 + lam)).sqrt()
    hpL = 1 / (2 * (lam * (1 + lam)).sqrt())          # h'(L)

    # ---------------- H table
    R = [0, 1 << 20]
    while R[-1] < (1 << 60):
        R.append(R[-1] + (R[-1] >> rstep))
    Hv = []
    nlin = 0
    for Ri in R:
        r = arb(Ri) / arb(1 << RF)                       # exact dyadic
        if (r - hpL).upper() <= 0:                       # rigorous r <= h'(L): linear region
            val = g0 - r * L
            nlin += 1
        else:
            # maximiser u* = -log(2r/(sqrt(r^2+1)+r)) evaluated at 192 bits; u0 := its ball midpoint (an exact
            # dyadic, accurate to ~2^-180, so phi'(u0) is ~0 and the tangent bound is tight even for huge r).
            ust = -(2 * r / ((r * r + 1).sqrt() + r)).log()
            u0 = arb(ust.mid())
            if (u0 - L).upper() > 0: u0 = arb(L.mid())
            if not (u0.lower() > 0): raise RuntimeError("u0 <= 0 at R=%d" % Ri)
            e = (-u0).exp()
            h0 = (1 - e).sqrt()
            phi0 = h0 - r * u0
            s = e / (2 * h0) - r
            b1 = phi0 - s * u0
            b2 = phi0 + s * (L - u0)
            v1, v2 = ceil_scaled(b1, HS), ceil_scaled(b2, HS)
            Hv.append(max(v1, v2)); continue
        Hv.append(ceil_scaled(val, HS))
    for i in range(1, len(Hv)):
        Hv[i] = min(Hv[i], Hv[i - 1])
    assert all(v >= 0 for v in Hv)

    # ---------------- Gamma table
    # J = smallest j with j/2^cstep >= 2(1+P/Q)  <=>  j*Q >= 2(P+Q) 2^cstep
    num = 2 * (P + Q) << cstep
    J = -((-num) // Q)
    Gv = []
    for j in range(J + 1):
        cfr = Fraction(j, 1 << cstep)
        c = exact_arb(cfr)
        cf = float(cfr)
        if cfr * Q >= 2 * (P + Q):
            Gv.append(ceil_scaled(g0 * c, HS)); continue
        # float root of l'(U) = 1/(U+c) - 0.5 e^U/(e^U+lam), decreasing; l'(0) > 0 here
        lp = lambda U: 1.0 / (U + cf) - 0.5 / (1 + lamf * math.exp(-U))
        lo, hi = 0.0, 1.0
        while lp(hi) > 0: hi *= 2
        for _ in range(200):
            mid = 0.5 * (lo + hi)
            if mid == lo or mid == hi: break
            if lp(mid) > 0: lo = mid
            else: hi = mid
        U0f = hi
        for _ in range(200):
            U0 = arb(U0f)
            eU = U0.exp()
            s = 1 / (U0 + c) - eU / (2 * (eU + lam))
            if s.upper() <= 0: break
            U0f = U0f * (1 + 2.0 ** -40) + 2.0 ** -60
        else:
            raise RuntimeError("could not certify s <= 0 at c=%s" % cfr)
        psi = (lam / (eU + lam)).sqrt() * (U0 + c)
        val = psi * (-s * U0).exp()
        Gv.append(ceil_scaled(val, HS))
    for j in range(len(Gv) - 2, -1, -1):
        Gv[j] = min(Gv[j], Gv[j + 1])
    G0 = ceil_scaled(g0, HS)

    with open(out, 'wb') as f:
        f.write(b"SUPCERT1")
        w = lambda *xs: f.write(struct.pack('<%dQ' % len(xs), *xs))
        w(P, Q, HS, RF, len(R)); w(*R); w(*Hv); w(cstep, len(Gv)); w(*Gv); w(G0)
    # float sanity: compare a few entries with float formulas
    def Hf(r):
        y = 2 * r / (math.sqrt(r * r + 1) + r); u = min(-math.log(y), Lf)
        return math.sqrt(1 - math.exp(-u)) - r * u
    worst = 0
    for i in range(0, len(R), max(1, len(R) // 2000)):
        r = R[i] / 2.0 ** RF
        if r == 0: continue
        d = Hv[i] / 2.0 ** HS - Hf(r)
        worst = max(worst, abs(d))
        assert d > -1e-12, (i, r, d)
    print("lambda=%d/%d  H: %d points (%d linear-region), Hv[0]=%.15f, max |Hv-Hf| on sample %.2e" %
          (P, Q, len(R), nlin, Hv[0] / 2.0 ** HS, worst))
    print("Gamma: %d points up to c=%.6f (2(1+lam)=%.6f), Gv[0]=%.15f, G0=%.15f" %
          (len(Gv), J / 2.0 ** cstep, 2 * (1 + lamf), Gv[0] / 2.0 ** HS, G0 / 2.0 ** HS))


if __name__ == '__main__':
    main()
