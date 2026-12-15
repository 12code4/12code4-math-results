#!/usr/bin/env python3
"""referee4 per-node bounds for the kagome claim (written from draft.tex Sec. 3 only).

alpha(d) = sup_{t in [0,1)^d} Psi_d(t),  Psi_d(t) = G(lam prod(1-t_i))^{q/2} (sum t_i^p)^{q/a},
q in (1,2), a = q/(q-1), p = a/2, G(F) = F/(1+F).

For q = 8/5: a = 8/3, p = 4/3, q/2 = 4/5, q/a = 3/5.  With t_i = u_i^3 (a bijection of [0,1]),
    Psi_d^5 = Phi_d(u) := G(F)^4 * (sum u_i^4)^3,   F = lam * prod (1 - u_i^3),
a RATIONAL function of u on the closed cube [0,1]^d (sup over [0,1) = max over [0,1] by continuity).
So alpha(d) <= T  <=>  max_{[0,1]^d} Phi_d <= T^5.  No two-value reduction is used: the FULL cube is
covered (restricted to the sorted region u_1 >= ... >= u_d, by permutation symmetry of Phi_d).

Rigour: interval arithmetic on IEEE doubles with every +,-,*,/ rounded outward by one ulp
(math.nextafter); only +,-,*,/ occur.  Constants lam and T^5 enter as outward-rounded intervals of
exact Fractions.  A box is discarded when an upper bound for Phi_d on it is <= the lower end of T^5.
Upper bounds used (min of): natural extension; monotone bound G(F(lo))^4 B(hi)^3 (F decreases,
G increases, B increases in every u_i); mean-value form Phi(c) + sum_i dPhi/du_i(box)*(box_i - c_i)
with the gradient from forward-mode interval AD.

d = 1 is also done in closed form: max_t t G(lam(1-t)) = (s-1)/(s+1), s = sqrt(1+lam).

Usage: referee4-kagome-node.py LAMNUM LAMDEN [mode]
  modes: xi      high-precision xi(k), k=1..5 and suggested P
         cert D P  rigorous check sup Phi_D <= (P/2^40)^5 on the full cube
         fam j P   rigorous check sup of the two-value family Psi^(j) (Lemma 3.2) <= P/2^40
         lower D P rigorous check that P/2^40 < alpha(D) (P too small) via a point value
"""
import sys, math
from fractions import Fraction as Fr
import mpmath as mp

nd, nu = math.nextafter, math.inf
def dn(x): return nd(x, -nu)
def up(x): return nd(x, nu)

class I:
    __slots__ = ('lo', 'hi')
    def __init__(s, lo, hi=None):
        s.lo = lo; s.hi = lo if hi is None else hi
    def __add__(s, o):
        if not isinstance(o, I): o = I(o)
        return I(dn(s.lo + o.lo), up(s.hi + o.hi))
    __radd__ = __add__
    def __neg__(s): return I(-s.hi, -s.lo)
    def __sub__(s, o):
        if not isinstance(o, I): o = I(o)
        return I(dn(s.lo - o.hi), up(s.hi - o.lo))
    def __rsub__(s, o): return I(o) - s
    def __mul__(s, o):
        if not isinstance(o, I): o = I(o)
        p = (s.lo * o.lo, s.lo * o.hi, s.hi * o.lo, s.hi * o.hi)
        return I(dn(min(p)), up(max(p)))
    __rmul__ = __mul__
    def __truediv__(s, o):
        if not isinstance(o, I): o = I(o)
        assert o.lo > 0 or o.hi < 0, "division by interval containing 0"
        p = (s.lo / o.lo, s.lo / o.hi, s.hi / o.lo, s.hi / o.hi)
        return I(dn(min(p)), up(max(p)))
    def sq(s):  # square, tight
        if s.lo >= 0: return I(dn(s.lo * s.lo), up(s.hi * s.hi))
        if s.hi <= 0: return I(dn(s.hi * s.hi), up(s.lo * s.lo))
        return I(0.0, up(max(s.lo * s.lo, s.hi * s.hi)))

def fr_iv(f):
    """outward interval around an exact Fraction"""
    x = float(f)  # correctly rounded
    return I(dn(x), up(x))

class AD:
    """value interval + gradient intervals"""
    __slots__ = ('v', 'g')
    def __init__(s, v, g): s.v = v; s.g = g
    def __add__(s, o):
        if isinstance(o, AD): return AD(s.v + o.v, [a + b for a, b in zip(s.g, o.g)])
        return AD(s.v + o, s.g)
    __radd__ = __add__
    def __rsub__(s, o): return AD(o - s.v, [-a for a in s.g])
    def __mul__(s, o):
        if isinstance(o, AD): return AD(s.v * o.v, [s.v * b + o.v * a for a, b in zip(s.g, o.g)])
        return AD(s.v * o, [a * o for a in s.g])
    __rmul__ = __mul__
    def __truediv__(s, o):  # o is AD
        q = s.v / o.v
        return AD(q, [(a - q * b) / o.v for a, b in zip(s.g, o.g)])
    def sq(s): return AD(s.v.sq(), [2.0 * s.v * a for a in s.g])

def phi_val(us, lam, ms=None):
    """Phi_d on a box (list of I), natural interval extension, no AD; ms = multiplicities (families)"""
    ms = ms or [1] * len(us)
    F = lam
    B = I(0.0)
    for u, m in zip(us, ms):
        u2 = u.sq()
        f1 = 1.0 - u2 * u
        for _ in range(m): F = F * f1
        B = B + float(m) * u2.sq()
    G = F / (1.0 + F)
    return G.sq().sq() * B.sq() * B

def phi_ad(us, lam, ms=None):
    d = len(us); ms = ms or [1] * d
    xs = [AD(u, [I(1.0) if j == i else I(0.0) for j in range(d)]) for i, u in enumerate(us)]
    F = AD(lam, [I(0.0)] * d)
    B = AD(I(0.0), [I(0.0)] * d)
    for x, m in zip(xs, ms):
        x2 = x.sq()
        f1 = 1.0 - x2 * x
        for _ in range(m): F = F * f1
        B = B + x2.sq() * I(float(m))
    G = F / (1.0 + F)
    return G.sq().sq() * B.sq() * B

def phi_mono(box, lam, ms=None):
    ms = ms or [1] * len(box)
    lo = [I(b[0]) for b in box]; hi = [I(b[1]) for b in box]
    F = lam
    for u, m in zip(lo, ms):
        for _ in range(m): F = F * (1.0 - u.sq() * u)
    B = I(0.0)
    for u, m in zip(hi, ms): B = B + float(m) * u.sq().sq()
    G = F / (1.0 + F)
    return (G.sq().sq() * B.sq() * B).hi

def upper(box, lam, ms=None):
    us = [I(a, b) for a, b in box]
    ub = min(phi_val(us, lam, ms).hi, phi_mono(box, lam, ms))
    return ub, us

def mvf(box, us, lam, ms=None):
    c = [0.5 * (a + b) for a, b in box]
    pc = phi_val([I(x) for x in c], lam, ms)
    ad = phi_ad(us, lam, ms)
    s = pc
    for (a, b), x, g in zip(box, c, ad.g):
        s = s + g * I(dn(a - x), up(b - x))
    return min(s.hi, ad.v.hi), pc.lo

def cert(D, P, lam_fr, maxboxes=50_000_000, ms=None):
    """ms=None: full cube [0,1]^D with sorted-region pruning.  ms=[j,1]: family Psi^(j) of Lemma 3.2
    (Phi^(j)(u,v) = G(lam(1-u^3)^j(1-v^3))^4 (j u^4 + v^4)^3 on [0,1]^2), no symmetry pruning."""
    lam = fr_iv(lam_fr)
    T5 = fr_iv(Fr(P, 2**40) ** 5).lo
    stack = [[(0.0, 1.0)] * D]
    n = 0; leaves = 0; best = 0.0; bestc = None; maxdepth = 0
    while stack:
        box = stack.pop(); n += 1
        if n > maxboxes: return False, n, leaves, best, bestc
        # sorted-region pruning: need u_1 >= u_2 >= ... possible
        if ms is None and any(box[i][1] < box[i + 1][0] for i in range(D - 1)):
            leaves += 1; continue
        if n % 1_000_000 == 0: print(f"  ... {n} boxes, stack {len(stack)}", flush=True)
        ub, us = upper(box, lam, ms)
        if ub <= T5: leaves += 1; continue
        ub2, lc = mvf(box, us, lam, ms)
        if lc > best: best = lc; bestc = [0.5 * (a + b) for a, b in box]
        if lc > T5:
            return False, n, leaves, best, bestc   # a point value already exceeds the target
        if ub2 <= T5: leaves += 1; continue
        w = [b - a for a, b in box]
        k = max(range(D), key=lambda i: w[i])
        if w[k] < 1e-12: return False, n, leaves, best, bestc
        a, b = box[k]; m = 0.5 * (a + b)
        b1 = list(box); b1[k] = (a, m)
        b2 = list(box); b2[k] = (m, b)
        stack.append(b1); stack.append(b2)
    return True, n, leaves, best, bestc

def xi_hp(lam_fr, k, dps=50):
    mp.mp.dps = dps
    lam = mp.mpf(lam_fr.numerator) / lam_fr.denominator
    h = lambda t: t * lam * (1 - t) ** k / (1 + lam * (1 - t) ** k)
    dh = lambda t: mp.diff(h, t)
    # unique interior critical point; bracket by scan
    ts = [mp.mpf(i) / 1000 for i in range(1, 1000)]
    vals = [h(t) for t in ts]
    i = max(range(len(ts)), key=lambda j: vals[j])
    t = mp.findroot(dh, (ts[i - 1], ts[i + 1]), solver='anderson')
    return mp.mpf(k) ** (mp.mpf(3) / 5) * h(t) ** (mp.mpf(4) / 5), t

def alpha1_closed(lam_fr, dps=60):
    mp.mp.dps = dps
    lam = mp.mpf(lam_fr.numerator) / lam_fr.denominator
    s = mp.sqrt(1 + lam)
    return ((s - 1) / (s + 1)) ** (mp.mpf(4) / 5)

def alpha1_iv_check(lam_fr, P):
    """rigorous: alpha(1) <= P/2^40  <=>  ((s-1)/(s+1))^4 <= (P/2^40)^5, mpmath iv at 200 bits"""
    iv = mp.iv; iv.prec = 200
    lam = iv.mpf(lam_fr.numerator) / lam_fr.denominator
    s = iv.sqrt(1 + lam)
    lhs = ((s - 1) / (s + 1)) ** 4
    rhs = (iv.mpf(P) / iv.mpf(2) ** 40) ** 5
    return lhs.b < rhs.a, lhs.a > rhs.b   # (P passes, P fails), both rigorous

def lower_check(D, P, lam_fr, k=None):
    """rigorous: exhibit a point u with Phi_D(u) > (P/2^40)^5, at the equal pattern of size k<=D"""
    best = None
    for kk in ([k] if k else range(1, D + 1)):
        xi, t = xi_hp(lam_fr, kk)
        u = float(mp.cbrt(t))
        us = [I(u)] * kk + [I(0.0)] * (D - kk)
        v = phi_val(us, fr_iv(lam_fr))
        T5 = fr_iv(Fr(P, 2**40) ** 5)
        ok = v.lo > T5.hi
        if best is None or v.lo > best[1]: best = (kk, v.lo, ok)
    return best

if __name__ == '__main__':
    lam_fr = Fr(int(sys.argv[1]), int(sys.argv[2]))
    mode = sys.argv[3] if len(sys.argv) > 3 else 'xi'
    if mode == 'xi':
        a1 = alpha1_closed(lam_fr)
        print(f"lam={lam_fr} q=8/5")
        print(f"alpha(1) closed form ((s-1)/(s+1))^(4/5) = {mp.nstr(a1, 25)}   2^40*alpha(1) = {mp.nstr(a1 * 2**40, 20)}")
        m = mp.mpf(0)
        for k in range(1, 6):
            x, t = xi_hp(lam_fr, k)
            m = max(m, x)
            print(f"xi({k}) = {mp.nstr(x, 25)}  t* = {mp.nstr(t, 15)}  2^40 xi = {mp.nstr(x * 2**40, 20)}  2^40 max_(k'<=k) xi = {mp.nstr(m * 2**40, 20)}")
    elif mode == 'cert':
        D, P = int(sys.argv[4]), int(sys.argv[5])
        import time; t0 = time.time()
        if D == 1:
            print("closed form (pass, fail):", alpha1_iv_check(lam_fr, P))
        ok, n, leaves, best, bestc = cert(D, P, lam_fr)
        print(f"CERT d={D} P={P} lam={lam_fr}: {'PASS' if ok else 'NOT PROVED'} boxes={n} leaves={leaves} "
              f"best point value^(1/5)*2^40={best ** 0.2 * 2**40:.3f} at {bestc} time={time.time() - t0:.1f}s")
    elif mode == 'fam':
        j, P = int(sys.argv[4]), int(sys.argv[5])
        import time; t0 = time.time()
        ok, n, leaves, best, bestc = cert(2, P, lam_fr, ms=[j, 1])
        print(f"FAM j={j} P={P} lam={lam_fr}: {'PASS' if ok else 'NOT PROVED'} boxes={n} leaves={leaves} "
              f"best point value^(1/5)*2^40={best ** 0.2 * 2**40:.3f} at {bestc} time={time.time() - t0:.1f}s")
    elif mode == 'lower':
        D, P = int(sys.argv[4]), int(sys.argv[5])
        print(f"LOWER d={D} P={P}:", lower_check(D, P, lam_fr))
