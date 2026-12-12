#!/usr/bin/env python3
"""referee5-488-node.py -- referee 5 (2026-12-05): per-node factors alpha_{lam,q}(d), written without reading
src/ssm/*.py or src/indep/arch/psi_arch.py.

  Psi_d(t) = G(F)^{q/2} (sum t_i^p)^{q-1},  F = lam prod(1-t_i),  G(F) = F/(1+F),  p = q/(2(q-1)),
  alpha(d) = sup_{[0,1)^d} Psi_d  (draft §3).  With q = Q1/Q2 put E = 2(Q1-Q2):
  Phi_d = Psi_d^{2 Q2} = G^{Q1} S^{E},  S = sum t_i^p.   (q = 141/100: Phi = G^141 S^82, p = 141/82.)
  So alpha(d) <= T  <=>  sup Phi_d <= T^{2 Q2}.  Phi_d is continuous on the closed cube [0,1]^d.

Rigour.  Interval arithmetic on doubles: every +,-,*,/ is rounded to nearest and then moved one ulp outward
(math.nextafter), which encloses the exact result (round-to-nearest error <= 1/2 ulp, also for subnormals).
t^{n/m} on a point t in [0,1] is enclosed by a float y moved outward until y^m vs t^n is VERIFIED with those
interval powers (no libm accuracy is assumed; pow() only supplies a starting guess).  Constants lam, T are exact
rationals entered as outward-rounded point intervals.

Branch and bound on the sorted region t_1 >= ... >= t_d of [0,1]^d (Psi_d is symmetric; boxes lying entirely
outside the sorted region are dropped, the rest cover it).  Upper bound on a box = min of
  (a) monotone bound  G(lam prod(1-lo))^{Q1} S(hi)^{E}   (G increasing, S increasing in each t_i), and
  (b) log mean-value bound  Phi(c) * exp(z),  z >= sup_box sum_i g_i (t_i - c_i),
      g_i = d log Phi / dt_i = -Q1 / ((1+F)(1-t_i)) + E p t_i^{p-1} / S   (interval over the box),
      with exp(z) <= 1/(1-z) for z < 1  (e^z (1-z) <= 1).
A box passes if that bound <= lower end of T^{2Q2}.

Lower bounds (to show a smaller P fails) are EXACT rational: t_i = u_i^m with u_i rational makes t_i^p =
u_i^n rational, so Phi(t) is an exact Fraction compared with (P/2^40)^{2Q2}.

alpha(1) in closed form [proved by hand]: max_t t G(lam(1-t)) = (s-1)/(s+1) at t = s/(s+1), s = sqrt(1+lam),
so alpha(1) = ((s-1)/(s+1))^{q/2}; checked exactly with rational bounds on s.

Usage:
  referee5-488-node.py LAMN LAMD QN QD xi                       mpmath values of xi(k), k=1..4 (50 digits, non-rigorous)
  referee5-488-node.py LAMN LAMD QN QD alpha1 P                 exact check P/2^40 >= alpha(1) (closed form) and P-1 ...
  referee5-488-node.py LAMN LAMD QN QD cert D P                 B&B: sup Psi_D <= P/2^40 on the full cube [0,1]^D
  referee5-488-node.py LAMN LAMD QN QD lower D k P              exact: Psi_D at the k-equal pattern > P/2^40 ?
"""
import sys, math, time
from fractions import Fraction as Fr
from math import nextafter, inf
import os
SYM = not os.environ.get('NOSYM')   # NOSYM=1: whole cube, no permutation reduction

def dn(x): return nextafter(x, -inf)
def up(x): return nextafter(x, inf)

class I:
    __slots__ = ("lo", "hi")
    def __init__(s, lo, hi=None):
        s.lo = lo; s.hi = lo if hi is None else hi
    def __add__(s, o):
        o = o if isinstance(o, I) else I(o)
        return I(dn(s.lo + o.lo), up(s.hi + o.hi))
    __radd__ = __add__
    def __sub__(s, o):
        o = o if isinstance(o, I) else I(o)
        return I(dn(s.lo - o.hi), up(s.hi - o.lo))
    def __rsub__(s, o): return I(o) - s
    def __neg__(s): return I(-s.hi, -s.lo)
    def __mul__(s, o):
        o = o if isinstance(o, I) else I(o)
        c = (s.lo * o.lo, s.lo * o.hi, s.hi * o.lo, s.hi * o.hi)
        return I(dn(min(c)), up(max(c)))
    __rmul__ = __mul__
    def __truediv__(s, o):
        o = o if isinstance(o, I) else I(o)
        assert o.lo > 0 or o.hi < 0, "division by interval containing 0"
        c = (s.lo / o.lo, s.lo / o.hi, s.hi / o.lo, s.hi / o.hi)
        return I(dn(min(c)), up(max(c)))
    def __rtruediv__(s, o): return I(o) / s
    def __repr__(s): return "[%.17g, %.17g]" % (s.lo, s.hi)

def frac_iv(fr):
    """outward-rounded enclosure of an exact rational"""
    x = float(fr)
    lo = x if Fr(x) <= fr else dn(x)
    hi = x if Fr(x) >= fr else up(x)
    return I(lo, hi)

def ipow(x, n):
    """x^n for an interval x >= 0, integer n >= 0 (square and multiply; monotone)"""
    assert x.lo >= 0
    r = I(1.0); b = x
    while n:
        if n & 1: r = r * b
        n >>= 1
        if n: b = b * b
    return r

_pc = {}
def rpow_pt(t, n, m):
    """enclosure [lo, hi] of t^(n/m), t a float in [0,1], verified with interval powers"""
    key = (t, n, m)
    if key in _pc: return _pc[key]
    if t == 0.0: res = (0.0, 0.0)
    elif t == 1.0: res = (1.0, 1.0)
    else:
        assert 0 < t < 1
        y = t ** (n / m)
        assert y > 0
        # compare y^m with t^n on mantissas (in [1/2,1), no underflow) and track powers of two exactly
        mt, et = math.frexp(t)
        B = ipow(I(mt), n)
        def scaled(y):
            my, ey = math.frexp(y)
            A = ipow(I(my), m)
            k = n * et - m * ey                    # t^n / y^m = (mt^n / my^m) * 2^k
            Bs = I(dn(math.ldexp(B.lo, k)), up(math.ldexp(B.hi, k)))
            return A, Bs                           # y^m >= t^n  if A.lo >= Bs.hi
        h = y
        while True:
            A, Bs = scaled(h)
            if A.lo >= Bs.hi: break
            h = up(h)
        l = y
        while True:
            A, Bs = scaled(l)
            if A.hi <= Bs.lo: break
            l = dn(l)
        res = (l, h)
    _pc[key] = res
    return res

def rpow(x, n, m):
    """t^(n/m) on an interval x within [0,1] (increasing function)"""
    return I(rpow_pt(x.lo, n, m)[0], rpow_pt(x.hi, n, m)[1])

class Prob:
    def __init__(s, lamF, qF):
        s.lamF = lamF; s.qF = qF
        s.Q1, s.Q2 = qF.numerator, qF.denominator
        s.E = 2 * (s.Q1 - s.Q2)                 # exponent of S in Phi
        pF = qF / (2 * (qF - 1))                 # p = q/(2(q-1)) = Q1 / E
        assert pF == Fr(s.Q1, s.E)
        s.pn, s.pm = pF.numerator, pF.denominator  # p = pn/pm
        s.pF = pF
        s.lam = frac_iv(lamF)
        s.pI = frac_iv(pF)
        s.N2 = 2 * s.Q2                          # Phi = Psi^{N2}
        # p - 1 = (pn - pm)/pm
    def G(s, F):  # increasing; endpoints separately (no dependency loss)
        lo = (I(F.lo) / (1.0 + I(F.lo))).lo
        hi = (I(F.hi) / (1.0 + I(F.hi))).hi
        return I(lo, hi)
    def phi_box_monotone(s, lo, hi):
        Fh = s.lam
        for a in lo: Fh = Fh * (1.0 - I(a))        # upper end used
        Gh = s.G(I(Fh.hi)).hi
        Sh = I(0.0)
        for a in hi: Sh = Sh + rpow(I(a), s.pn, s.pm)
        return (ipow(I(Gh), s.Q1) * ipow(I(Sh.hi), s.E)).hi
    def phi_point(s, t):
        F = s.lam
        for a in t: F = F * (1.0 - I(a))
        Gv = s.G(F)
        S = I(0.0)
        for a in t: S = S + rpow(I(a), s.pn, s.pm)
        return ipow(Gv, s.Q1) * ipow(S, s.E)
    def phi_box_mv(s, lo, hi):
        d = len(lo)
        if any(h >= 1.0 for h in hi): return inf
        boxes = [I(l, h) for l, h in zip(lo, hi)]
        S = I(0.0)
        for b in boxes: S = S + rpow(b, s.pn, s.pm)
        if S.lo <= 0: return inf
        F = s.lam
        for b in boxes: F = F * (1.0 - b)
        c = [0.5 * (l + h) for l, h in zip(lo, hi)]
        c = [min(max(ci, l), h) for ci, l, h in zip(c, lo, hi)]
        Pc = s.phi_point(c).hi
        z = I(0.0)
        Ep = s.E * s.pI                            # E p
        for i in range(d):
            tpm1 = rpow(boxes[i], s.pn - s.pm, s.pm)   # t^{p-1}
            g = (-s.Q1) / ((1.0 + F) * (1.0 - boxes[i])) + Ep * tpm1 / S
            z = z + g * I(dn(lo[i] - c[i]), up(hi[i] - c[i]))   # enclosure of t_i - c_i over the box
        zh = z.hi
        if zh >= 0.5: return inf
        return (I(Pc) / (1.0 - I(zh))).hi
    def target(s, P):
        T = frac_iv(Fr(P, 2 ** 40))
        return ipow(T, s.N2)

def cert(pb, D, P, minw=1e-12, verbose=True):
    t0 = time.time()
    TT = pb.target(P); T = TT.lo
    stack = [([0.0] * D, [1.0] * D)]
    nbox = 0; npass = 0; best = (0.0, None)
    while stack:
        lo, hi = stack.pop()
        if SYM and any(hi[i] < lo[i + 1] for i in range(D - 1)): continue   # entirely outside sorted region
        nbox += 1
        b = pb.phi_box_monotone(lo, hi)
        if b > T:
            b = min(b, pb.phi_box_mv(lo, hi))
        if b <= T:
            npass += 1; continue
        c = [0.5 * (l + h) for l, h in zip(lo, hi)]
        pc = pb.phi_point(c).lo
        if pc > best[0]: best = (pc, c)
        if pc > TT.hi:
            print("  FAIL: Phi at %s exceeds T^%d (interval-rigorous)" % (c, pb.N2)); return False, nbox, best
        w = [h - l for l, h in zip(lo, hi)]
        k = max(range(D), key=lambda i: w[i])
        if w[k] < minw:
            print("  UNRESOLVED box", lo, hi); return False, nbox, best
        m = 0.5 * (lo[k] + hi[k])
        l2 = lo[:]; h2 = hi[:]; h2[k] = m; l2[k] = m
        stack.append((lo, h2)); stack.append((l2, hi))
    if verbose:
        bp = best[1]
        print("  boxes %d (passed %d) time %.1fs; best centre %s, Psi there ~ %.15f" %
              (nbox, npass, time.time() - t0, None if bp is None else [round(x, 6) for x in bp],
               best[0] ** (1.0 / pb.N2) if best[0] > 0 else 0.0))
    return True, nbox, best

# ------------------------------------------------------------------ exact lower bounds
def phi_exact_u(pb, us):
    """Phi at t_i = u_i^pm (u_i rational): t_i^p = u_i^pn exactly"""
    F = pb.lamF
    for u in us: F *= (1 - u ** pb.pm)
    Gv = F / (1 + F)
    S = sum((u ** pb.pn for u in us), Fr(0))
    return Gv ** pb.Q1 * S ** pb.E

def xi_mp(lam, q, k, dps=50):
    import mpmath as mp
    mp.mp.dps = dps
    lam = mp.mpf(lam.numerator) / lam.denominator; q = mp.mpf(q.numerator) / q.denominator
    f = lambda t: k ** (q - 1) * (t * lam * (1 - t) ** k / (1 + lam * (1 - t) ** k)) ** (q / 2)
    # maximiser: d/dt log(t G(lam(1-t)^k)) = 0  <=>  (1-t)(1+lam(1-t)^k) = k t
    g = lambda t: (1 - t) * (1 + lam * (1 - t) ** k) - k * t
    ts = mp.findroot(g, (mp.mpf('0.01'), mp.mpf('0.999')), solver='illinois')
    return f(ts), ts

def lower(pb, D, k, P):
    """exact: is Psi_D at (x,..,x [k times], 0..) > P/2^40 for x near the xi(k) maximiser?"""
    import mpmath as mp
    v, ts = xi_mp(pb.lamF, pb.qF, k)
    u = Fr(int(mp.nint(ts ** (mp.mpf(1) / pb.pm) * 10 ** 15)), 10 ** 15)
    us = [u] * k + [Fr(0)] * (D - k)
    lhs = phi_exact_u(pb, us)
    rhs = Fr(P, 2 ** 40) ** pb.N2
    return lhs > rhs, float(u) ** pb.pm, v

def alpha1(pb, P):
    """closed form alpha(1) = ((s-1)/(s+1))^{q/2}, s = sqrt(1+lam). Exact: (P/2^40)^{N2} >= c^{Q1} with c=(s-1)/(s+1)."""
    X = 1 + pb.lamF
    # rational s_lo <= s <= s_hi, s = sqrt(X)
    sc = 10 ** 40
    a = math.isqrt(X.numerator * sc * sc // X.denominator)
    s_lo, s_hi = Fr(a, sc), Fr(a + 1, sc)
    assert s_lo * s_lo <= X <= s_hi * s_hi
    c_lo = (s_lo - 1) / (s_lo + 1); c_hi = (s_hi - 1) / (s_hi + 1)   # (s-1)/(s+1) increasing in s
    T = Fr(P, 2 ** 40) ** pb.N2
    return T >= c_hi ** pb.Q1, T < c_lo ** pb.Q1, (float(c_lo), float(c_hi))

if __name__ == "__main__":
    a = sys.argv
    lamF = Fr(int(a[1]), int(a[2])); qF = Fr(int(a[3]), int(a[4]))
    pb = Prob(lamF, qF)
    mode = a[5]
    print("# lam = %s, q = %s, p = %s, Phi = G^%d S^%d = Psi^%d" % (lamF, qF, pb.pF, pb.Q1, pb.E, pb.N2), flush=True)
    if mode == "xi":
        for k in range(1, 5):
            v, ts = xi_mp(lamF, qF, k)
            print("  xi(%d) = %s   t* = %s   2^40 xi = %s" % (k, str(v)[:40], str(ts)[:20], str(v * 2 ** 40)[:24]))
    elif mode == "alpha1":
        P = int(a[6])
        ok, fails, cc = alpha1(pb, P)
        print("  closed form: c=(s-1)/(s+1) in [%.17g, %.17g]; P/2^40 >= alpha(1): %s; P/2^40 < alpha(1) (P too small): %s" % (cc[0], cc[1], ok, fails))
    elif mode == "cert":
        D = int(a[6]); P = int(a[7])
        ok, nb, best = cert(pb, D, P)
        print("  CERT D=%d P=%d: %s" % (D, P, "PASS (sup Psi_D <= P/2^40 on [0,1]^D)" if ok else "FAIL"))
    elif mode == "lower":
        D = int(a[6]); k = int(a[7]); P = int(a[8])
        res, x, v = lower(pb, D, k, P)
        print("  LOWER D=%d, %d-equal pattern x=%.12f (xi(%d)~%s): Psi_D > P/2^40 for P=%d: %s" % (D, k, x, k, str(v)[:20], P, res))
