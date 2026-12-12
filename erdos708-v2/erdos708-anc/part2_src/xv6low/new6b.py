# Checker B for Prop XV7 (notes/xv6-lower-claude-2026-12-04.md, §4 and §5), written from the note's
# statements of Lemma C1C and Lemma C2P, not from new6a.py.  mpmath interval arithmetic (iv, 40 digits).
# Differences from checker A on purpose:
#  - Case 1: the UNEXPANDED bound  f(x, k) = x + k * Phi_t(x/k),
#        Phi_t(xi) = A^2 w^2/t^2 + A w xi/t + A w t (A w + (2 y_m - t) xi)/M,  w = 1 - d xi,
#    and its sup over the box [0, 1/T] x [y_m, n] by adaptive bisection with interval enclosures (no endpoint or
#    vertex argument, no expansion);
#  - Case 2: G(u) >= 0 is verified on the whole interval [u_lo, u_hi] by adaptive bisection (no concavity, no split
#    point), which is exactly what the proof of Lemma C2P needs for r >= 2; plus (i), (ii), (v).
#  - FAIL is certified by a point: a certified f(x, k) >= 1 at some box point, a certified G(u) < 0 at some u inside
#    [u_lo, u_hi], or (Zc), (i), (ii), (v) certainly false.
# usage: new6b.py pass c n [n ...]     certified PASS at each n (own search over the grid)
#        new6b.py range c n1 n2 step   PASS at n1, n1+step, ..., and n2
#        new6b.py fail c n             certified FALSE at n for every grid point
import sys
from fractions import Fraction as Fr
from mpmath import iv, mpf
iv.dps = 40
sys.dont_write_bytecode = True

def I(x):
    x = Fr(x); return iv.mpf(x.numerator) / x.denominator
def lo(a): return a.a
def hi(a): return a.b
def vmin(a, b): return iv.mpf([min(a.a, b.a), min(a.b, b.b)])
def vmax(a, b): return iv.mpf([max(a.a, b.a), max(a.b, b.b)])
def cbrt(a): return iv.exp(iv.log(a) / 3)

TG = [Fr(i, 100) for i in range(110, 401)]
LM = [Fr(1), Fr(3, 4), Fr(1, 2), Fr(1, 4), Fr(0)]

class S:
    def __init__(s, n, c):
        s.nn = n; s.n = I(n); s.c = Fr(c)
        s.M = I(Fr(c) * n * n)
        s.sig = iv.sqrt(s.M / s.n); s.M3 = cbrt(s.M); X = 1 / s.M3
        s.eta = vmin(1 / s.sig, X / (1 - X))
        s.om = vmin(cbrt((1 + 1 / s.sig) / s.M), 1 / (s.M3 - 1))
        s.A = 1 + s.eta
        s.tau = s.M / (2 * s.n); s.ym = s.M / (2 * s.n - 1); s.d = s.ym - 1
        s.sM = iv.sqrt(s.M)

    def f(s, x, k, t):
        xi = x / k; w = 1 - s.d * xi; A = s.A
        Phi = A * A * w * w / (t * t) + A * w * xi / t + A * w * t * (A * w + (2 * s.ym - t) * xi) / s.M
        return x + k * Phi

    def c1(s, T, maxbox=20000):
        # returns True / False / None
        T = I(T)
        zc = (T - 1) * (1 - s.om)
        if hi(zc) < 1: return False
        if lo(zc) < 1: return None
        if not (hi(s.M3) <= lo(s.d) and hi(s.A) <= 2): return None      # side conditions (S) of Lemma C1C
        X = 1 / T
        res = True
        for t in (s.tau, s.M3):
            stack = [(mpf(0), hi(X), lo(s.ym), s.nn)]
            nb = 0
            while stack:
                x0, x1, k0, k1 = stack.pop(); nb += 1
                if nb > maxbox: return None
                v = s.f(iv.mpf([x0, x1]), iv.mpf([k0, k1]), t)
                if hi(v) < 1: continue
                xm = (x0 + x1) / 2; km = (k0 + k1) / 2
                if xm <= lo(X) and km >= hi(s.ym):          # a point of the true domain
                    pv = s.f(iv.mpf(xm), iv.mpf(km), t)
                    if lo(pv) >= 1: return False
                if k1 >= hi(s.ym):
                    pc = s.f(iv.mpf(min(x1, lo(X))), iv.mpf(k1), t)
                    if lo(pc) >= 1: return False
                if (x1 - x0) * s.nn > (k1 - k0) * hi(X):
                    stack += [(x0, xm, k0, k1), (xm, x1, k0, k1)]
                else:
                    stack += [(x0, x1, k0, km), (x0, x1, km, k1)]
        return res

    def c2(s, T, lam, maxint=4000):
        T = I(T); lam = I(lam); n = s.n
        Lmin = s.ym - 1
        if lo(Lmin) >= s.nn - 1: return True
        dl = (1 + lam) / 2; rho = lam / dl; U = 2 - lam; b = 1 + lam / 2; E = 2
        Yh = (T * n - Lmin) * (1 + s.eta)
        Zh = vmax((T * n - Lmin) * (1 + s.eta) + 2 * rho * (Lmin + 1), (T * n - (n - 1)) * (1 + s.eta) + 2 * rho * n)
        tau = s.tau
        def one(zz):           # Psi at a real point (Psi is continuous and nondecreasing in z)
            cmp = iv.mpf(zz) < 2 * tau
            if cmp is True: return iv.mpf(zz) ** 2 / 4
            if cmp is False: return tau * (iv.mpf(zz) - tau)
            return vmax(iv.mpf(zz) ** 2 / 4, tau * (iv.mpf(zz) - tau))
        P = iv.mpf([lo(one(lo(Zh))), hi(one(hi(Zh)))])
        th = P / (2 * s.M); kap = dl * (1 - th)
        if lo(th) >= 1: return False
        if hi(th) >= 1: return None
        out = True
        r2 = 2 * iv.sqrt(vmin(tau, Yh)) - kap * s.sM            # (ii): need <= 0
        if lo(r2) > 0: return False
        if hi(r2) > 0: out = None
        sM = s.sM
        G = lambda u: dl * (sM * u - Zh * u ** 3 / (2 * sM) + u ** 5 / (2 * sM)) - U / 2 * Yh - b * u * u
        Gt = lambda u: kap * sM * u - U / 2 * Yh - b * u * u
        vt = tau <= Yh / 2
        if vt is not False:
            g = Gt(iv.sqrt(tau))
            if hi(g) < 0 and vt is True: return False
            if lo(g) < 0: out = None
        ulo = iv.sqrt(s.M3); uhi = iv.sqrt(vmin(tau, Yh / 2))
        if lo(ulo) > hi(uhi): return False
        a0, a1 = lo(ulo), hi(uhi)
        stack = [(a0, a1)]; nb = 0
        while stack:
            u0, u1 = stack.pop(); nb += 1
            if nb > maxint: return None
            g = G(iv.mpf([u0, u1]))
            if lo(g) >= 0: continue
            um = (u0 + u1) / 2
            if hi(ulo) <= um <= lo(uhi):
                gp = G(iv.mpf(um))
                if hi(gp) < 0: return False
            stack += [(u0, um), (um, u1)]
        return out

def AND(a, b):
    if a is False or b is False: return False
    if a is True and b is True: return True
    return None

def find_pass(n, c):
    s = S(n, c)
    # least grid T with c1 True (c1 is monotone in T by the note), then lam
    lo_i, hi_i = -1, len(TG) - 1
    if s.c1(TG[hi_i]) is not True: return None
    while hi_i - lo_i > 1:
        mid = (lo_i + hi_i) // 2
        if s.c1(TG[mid]) is True: hi_i = mid
        else: lo_i = mid
    for j in range(hi_i, min(hi_i + 3, len(TG))):
        for lam in LM:
            if s.c2(TG[j], lam) is True: return (TG[j], lam)
    return None

def fail_all(n, c):
    s = S(n, c); cnt = {'C1': 0, 'C2': 0, 'undecided': 0, 'TRUE': 0}
    c1cache = {}
    for T in TG:
        r1 = s.c1(T, maxbox=4000)
        for lam in LM:
            if r1 is False: cnt['C1'] += 1; continue
            r2 = s.c2(T, lam)
            if r2 is False: cnt['C2'] += 1
            elif r1 is True and r2 is True: cnt['TRUE'] += 1
            else: cnt['undecided'] += 1
    return cnt

if __name__ == '__main__':
    cmd = sys.argv[1]; c = Fr(sys.argv[2])
    if cmd == 'pass':
        for a in sys.argv[3:]:
            n = int(a); print('B pass c=%s n=%d: %s' % (sys.argv[2], n, find_pass(n, c)), flush=True)
    elif cmd == 'range':
        n1, n2, st = int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]); bad = []; cnt = 0
        for n in sorted(set(list(range(n1, n2 + 1, st)) + [n2])):
            cnt += 1
            if find_pass(n, c) is None: bad.append(n)
        print('B range c=%s n=%d..%d step %d (%d values): no certified pass at %s' % (sys.argv[2], n1, n2, st, cnt, bad), flush=True)
    elif cmd == 'fail':
        n = int(sys.argv[3]); r = fail_all(n, c)
        print('B fail c=%s n=%d: %s (of %d)' % (sys.argv[2], n, r, len(TG) * len(LM)), flush=True)
