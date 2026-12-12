#!/usr/bin/env python3
"""Independent exact final step for a bridges_per certificate (referee of 4.6.12 W = 35, machine 3, 2026-11-28).

Written from scratch for this review; imports nothing from the repository and uses no Fraction arithmetic in the
renewal (exact dyadic integers instead), so it shares no code path with bridges_per_post.py, cert_centered.py,
cert_fable.py or cert_indep.py.

Input lines (hex doubles, read exactly):
  XC x
  CERT i W j Plo Phi chi theta    (W < Wmax: B_W^{ij}(x) in [Plo, Phi + chi*theta/(1-theta)], Lemma L2 / Lemma 4)
  LOW  i W j Plo                  (W = Wmax: B_W^{ij}(x) >= Plo, Theorem B')
A missing key is B = 0 (completeness is checked separately, comp_check.py).

Arithmetic.  Every hex double is a dyadic rational m 2^e; sums and products of dyadics are dyadic, so the whole
interval renewal is exact in Python integers (class Dy).  The only non-dyadic number is the tail chi*theta/(1-theta);
the upper end Phi + chi*theta/(1-theta) is rounded UP to a multiple of 2^-GRID (default 200), which can only widen a
valid bracket (the check becomes slightly stronger than needed).

Final steps (Theorem M: rho(sum_W A_W(x)) >= 1 => mu >= 1/x, with A_W >= 0 the irreducible-bridge matrices):
  naive  : the left interval renewal  A_W = B_W - sum_{0<W'<W} A_W' B_{W-W'}:
             A^lo_W = B^lo_W - sum max(A^hi_W',0) B^hi_{W-W'},   A^hi_W = B^hi_W - sum max(A^lo_W',0) B^lo_{W-W'}
           (W = Wmax: A^lo only);
  right  : the same with the last irreducible piece, B_W = A_W + sum B_W' A_{W-W'};
  center : resolvent form.  Bt = midpoints, R = radii (W < Wmax), Gt = (I + Bt)^{-1} mod z^Wmax.  With E = B - Bt,
           (I + B)^{-1} = sum_k (-Gt E)^k Gt, so |G - Gt| <= Q |Gt|, Q = sum_{k>=1} (|Gt| R)^k (coefficientwise),
           computed as Q_W = P_W + sum_{a<W} P_a Q_{W-a}, P = |Gt| R.  A = I - G, so A_W in [-Gt_W -/+ D_W],
           D = Q |Gt|; top: A^lo_Wmax = B^lo_Wmax - sum max(A^hi_W',0) B^hi_{Wmax-W'}.
  In each case M = sum_W max(A^lo_W, 0) <= sum_W A_W entrywise.
Decision rho(M) >= 1, vector-free [literature: Berman-Plemmons, Nonnegative Matrices, Thm 6.2.3]: for M >= 0,
  rho(M) < 1  <=>  I - M is a nonsingular M-matrix  <=>  every leading principal minor of I - M is > 0.
  So some leading principal minor <= 0  =>  rho(M) >= 1.  Minors computed exactly by Bareiss elimination on the
  integer matrix 2^E (I - M) (the k-th pivot is 2^{Ek} times the k-th leading minor: same sign).
Also: Collatz-Wielandt check M v >= v with my own float Perron vector rounded to 2^-50, and with the file's V lines.
Robustness (--reserve): (a) uniform relative delta on every endpoint (lo(1-delta), hi(1+delta); LOW: lo(1-delta)),
  the lab's definition, vector-free; (b) radius scaling s: every CERT bracket replaced by [mid - s r, mid + s r]
  (LOW unchanged), i.e. "how many times wider could the computed brackets be", vector-free.  Bisection.
Usage: python3 final_check.py CERT [--reserve] [--methods naive,right,center] [--grid 200]
"""
import argparse
import math
import sys
import time


class Dy:
    """exact dyadic rational m * 2^e (m, e Python ints)."""
    __slots__ = ('m', 'e')

    def __init__(self, m, e=0):
        self.m, self.e = m, e

    @staticmethod
    def fromhex(s):
        f = float.fromhex(s)
        if f == 0.0:
            return Dy(0, 0)
        n, d = f.as_integer_ratio()          # d is a power of two
        return Dy(n, -(d.bit_length() - 1))

    def __add__(a, b):
        if a.m == 0:
            return b
        if b.m == 0:
            return a
        if a.e <= b.e:
            return Dy(a.m + (b.m << (b.e - a.e)), a.e)
        return Dy((a.m << (a.e - b.e)) + b.m, b.e)

    def __neg__(a):
        return Dy(-a.m, a.e)

    def __sub__(a, b):
        return a + (-b)

    def __mul__(a, b):
        if a.m == 0 or b.m == 0:
            return ZERO
        return Dy(a.m * b.m, a.e + b.e)

    def sign(a):
        return (a.m > 0) - (a.m < 0)

    def pos(a):
        return a if a.m > 0 else ZERO

    def __abs__(a):
        return Dy(abs(a.m), a.e)

    def half(a):
        return Dy(a.m, a.e - 1)

    def cmp(a, b):
        return (a - b).sign()

    def __float__(a):
        if a.m == 0:
            return 0.0
        mm, sh = abs(a.m), max(0, abs(a.m).bit_length() - 60)
        f = math.ldexp(float(mm >> sh), a.e + sh)           # truncated to 60 bits: display only
        return f if a.m > 0 else -f


ZERO = Dy(0, 0)
ONE = Dy(1, 0)


def ceil_grid(num, den, grid):
    """smallest multiple of 2^-grid that is >= num/den (num, den ints, den > 0), as Dy."""
    q = -((-num << grid) // den)
    return Dy(q, -grid)


def frac_of(f):
    n, d = f.as_integer_ratio()
    return n, d


def parse(fn, grid):
    xc, cert, low, V = None, {}, {}, {}
    for line in open(fn, encoding='utf-8', errors='replace'):
        t = line.split()
        if not t:
            continue
        if t[0] == 'XC':
            if xc is not None and xc != t[1]:
                raise SystemExit('two different XC lines')
            xc = t[1]
        elif t[0] == 'CERT':
            k = (int(t[1]), int(t[2]), int(t[3]))
            if k in cert:
                raise SystemExit(f'duplicate CERT {k}')
            cert[k] = t[4:8]
        elif t[0] == 'LOW':
            k = (int(t[1]), int(t[2]), int(t[3]))
            if k in low:
                raise SystemExit(f'duplicate LOW {k}')
            low[k] = t[4]
        elif t[0] == 'V':
            V[int(t[1])] = t[2]
    keys = list(cert) + list(low)
    Wmax = max(k[1] for k in keys)
    if any(k[1] >= Wmax for k in cert) or any(k[1] != Wmax for k in low):
        raise SystemExit('CERT must be W < Wmax and LOW exactly W = Wmax')
    cls = sorted({k[0] for k in keys} | {k[2] for k in keys})
    lo, hi = {}, {}
    for k, (a, b, c, d) in cert.items():
        Plo, Phi, chi, th = (float.fromhex(z) for z in (a, b, c, d))
        if not (0 <= Plo <= Phi and chi >= 0 and 0 <= th < 1):
            raise SystemExit(f'bad CERT line {k}')
        # upper end Phi + chi*th/(1-th), exactly, then rounded up to the 2^-grid grid
        pn, pd = frac_of(Phi); cn, cd = frac_of(chi); tn, td = frac_of(th)
        # chi*th/(1-th) = (cn/cd)(tn/td)/((td-tn)/td) = cn*tn/(cd*(td-tn))
        num = pn * cd * (td - tn) + cn * tn * pd
        den = pd * cd * (td - tn)
        lo[k] = Dy.fromhex(a)
        hi[k] = ceil_grid(num, den, grid)
        if hi[k].cmp(lo[k]) < 0:
            raise SystemExit('hi < lo')
    for k, a in low.items():
        lo[k] = Dy.fromhex(a)
        if lo[k].sign() < 0:
            raise SystemExit('negative LOW')
    return dict(xc=xc, cert=cert, low=low, V=V, Wmax=Wmax, cls=cls, lo=lo, hi=hi)


def zeros(n):
    return [[ZERO] * n for _ in range(n)]


def mmul(X, Y):
    n = len(X)
    out = zeros(n)
    for a in range(n):
        Xa = X[a]
        for k in range(n):
            x = Xa[k]
            if x.m == 0:
                continue
            Yk = Y[k]
            row = out[a]
            for b in range(n):
                y = Yk[b]
                if y.m:
                    row[b] = row[b] + x * y
    return out


def madd(X, Y):
    return [[X[a][b] + Y[a][b] for b in range(len(X))] for a in range(len(X))]


def mabs(X):
    return [[abs(z) for z in r] for r in X]


def mpos(X):
    return [[z.pos() for z in r] for r in X]


def boxes(P, delta=None, scale=None):
    """B^lo[W], B^hi[W] (W < Wmax: both; Wmax: lo only) as matrices over the class index.
    delta = (num, den): uniform relative perturbation, lo(1-delta), hi(1+delta) (exact dyadic only if den is a
    power of two; we use delta = k 2^-p).  scale = Dy s: CERT brackets [mid - s r, mid + s r], clipped at 0."""
    cls, Wmax = P['cls'], P['Wmax']
    ix = {c: a for a, c in enumerate(cls)}
    n = len(cls)
    Blo = [zeros(n) for _ in range(Wmax + 1)]
    Bhi = [zeros(n) for _ in range(Wmax + 1)]
    for k, v in P['lo'].items():
        i, W, j = k
        l = v
        h = P['hi'].get(k)
        if scale is not None and h is not None:
            mid = (l + h).half(); r = (h - l).half()
            l = (mid - scale * r).pos(); h = mid + scale * r
        if delta is not None:
            l = l - l * delta
            if h is not None:
                h = h + h * delta
        Blo[W][ix[i]][ix[j]] = l
        if h is not None:
            Bhi[W][ix[i]][ix[j]] = h
    return Blo, Bhi


def naive_left(Blo, Bhi, Wmax, n):
    Alo, Ahi = [None] * (Wmax + 1), [None] * (Wmax + 1)
    nneg = 0
    for W in range(1, Wmax + 1):
        lo = [r[:] for r in Blo[W]]
        hi = [r[:] for r in Bhi[W]] if W < Wmax else None
        for W1 in range(1, W):
            lo = madd(lo, [[-z for z in r] for r in mmul(mpos(Ahi[W1]), Bhi[W - W1])])
            if hi is not None:
                hi = madd(hi, [[-z for z in r] for r in mmul(mpos(Alo[W1]), Blo[W - W1])])
        Alo[W] = lo
        if hi is not None:
            Ahi[W] = hi
            nneg += sum(1 for r in hi for z in r if z.m < 0)
    return Alo, Ahi, nneg


def naive_right(Blo, Bhi, Wmax, n):
    """last irreducible piece: A_W = B_W - sum_{0<W'<W} B_W' A_{W-W'}."""
    Alo, Ahi = [None] * (Wmax + 1), [None] * (Wmax + 1)
    nneg = 0
    for W in range(1, Wmax + 1):
        lo = [r[:] for r in Blo[W]]
        hi = [r[:] for r in Bhi[W]] if W < Wmax else None
        for W1 in range(1, W):
            lo = madd(lo, [[-z for z in r] for r in mmul(Bhi[W1], mpos(Ahi[W - W1]))])
            if hi is not None:
                hi = madd(hi, [[-z for z in r] for r in mmul(Blo[W1], mpos(Alo[W - W1]))])
        Alo[W] = lo
        if hi is not None:
            Ahi[W] = hi
            nneg += sum(1 for r in hi for z in r if z.m < 0)
    return Alo, Ahi, nneg


def center(Blo, Bhi, Wmax, n):
    Bt = [None] + [[[(Blo[W][a][b] + Bhi[W][a][b]).half() for b in range(n)] for a in range(n)] for W in range(1, Wmax)]
    R = [None] + [[[(Bhi[W][a][b] - Blo[W][a][b]).half() for b in range(n)] for a in range(n)] for W in range(1, Wmax)]
    I = zeros(n)
    for a in range(n):
        I[a][a] = ONE
    Gt = [I] + [None] * (Wmax - 1)
    for W in range(1, Wmax):
        S = zeros(n)
        for b in range(1, W + 1):
            S = madd(S, mmul(Bt[b], Gt[W - b]))
        Gt[W] = [[-z for z in r] for r in S]
    aG = [mabs(g) for g in Gt]
    P = [None] + [None] * (Wmax - 1)          # P_W = sum_{a+b=W, b>=1} |Gt_a| R_b
    for W in range(1, Wmax):
        S = zeros(n)
        for b in range(1, W + 1):
            S = madd(S, mmul(aG[W - b], R[b]))
        P[W] = S
    Q = [None] * Wmax                          # Q = P + P Q
    for W in range(1, Wmax):
        S = [r[:] for r in P[W]]
        for a in range(1, W):
            S = madd(S, mmul(P[a], Q[W - a]))
        Q[W] = S
    Alo, Ahi = [None] * (Wmax + 1), [None] * (Wmax + 1)
    nneg = 0
    for W in range(1, Wmax):
        D = zeros(n)
        for a in range(1, W + 1):
            D = madd(D, mmul(Q[a], aG[W - a]))
        At = [[-z for z in r] for r in Gt[W]]
        Alo[W] = [[At[a][b] - D[a][b] for b in range(n)] for a in range(n)]
        Ahi[W] = [[At[a][b] + D[a][b] for b in range(n)] for a in range(n)]
        nneg += sum(1 for r in Ahi[W] for z in r if z.m < 0)
    S = zeros(n)
    for W1 in range(1, Wmax):
        S = madd(S, mmul(mpos(Ahi[W1]), Bhi[Wmax - W1]))
    Alo[Wmax] = [[Blo[Wmax][a][b] - S[a][b] for b in range(n)] for a in range(n)]
    return Alo, Ahi, nneg


def total(Alo, Wmax, n):
    M = zeros(n)
    for W in range(1, Wmax + 1):
        M = madd(M, mpos(Alo[W]))
    return M


def leading_minors_sign(M):
    """signs of the leading principal minors of I - M, exactly (Bareiss on 2^E (I - M))."""
    n = len(M)
    K = [[ONE - M[a][b] if a == b else -M[a][b] for b in range(n)] for a in range(n)]
    E = -min(z.e for r in K for z in r if z.m != 0)
    A = [[(z.m << (z.e + E)) if z.m else 0 for z in r] for r in K]
    signs, minors_float = [], []
    prev = 1
    for k in range(n):
        piv = A[k][k]                      # = 2^{E(k+1)} * leading minor of order k+1
        signs.append((piv > 0) - (piv < 0))
        minors_float.append(piv / (1 << (E * (k + 1))))     # display only (exact int / int, rounded once)
        if piv == 0:
            break
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                A[i][j] = (A[i][j] * piv - A[i][k] * A[k][j]) // prev   # exact (Bareiss)
        prev = piv
    return signs, minors_float


def rho_ge_1(M):
    s, mf = leading_minors_sign(M)
    return any(z <= 0 for z in s), s, mf


def perron_float(M, iters=20000):
    n = len(M)
    Mf = [[float(z) for z in r] for r in M]
    v = [1.0] * n
    for _ in range(iters):
        w = [v[a] + sum(Mf[a][b] * v[b] for b in range(n)) for a in range(n)]
        s = sum(w)
        v = [z / s for z in w]
    Mv = [sum(Mf[a][b] * v[b] for b in range(n)) for a in range(n)]
    lam = min(Mv[a] / v[a] for a in range(n) if v[a] > 1e-300)
    return lam, v


def cw_check(M, v):
    """exact Collatz-Wielandt: v >= 0, v != 0, M v >= v.  v: list of Dy."""
    n = len(M)
    if any(z.m < 0 for z in v) or all(z.m == 0 for z in v):
        return False, None
    Mv = [ZERO] * n
    for a in range(n):
        s = ZERO
        for b in range(n):
            s = s + M[a][b] * v[b]
        Mv[a] = s
    ok = all(Mv[a].cmp(v[a]) >= 0 for a in range(n))
    rat = min(float(Mv[a]) / float(v[a]) for a in range(n) if v[a].m > 0)
    return ok, rat


def dy_of_rational_str(s):
    p, q = s.split('/')
    p, q = int(p), int(q)
    if q & (q - 1):
        raise SystemExit('V not dyadic')
    return Dy(p, -(q.bit_length() - 1))


METHODS = {'naive': naive_left, 'right': naive_right, 'center': center}


def evaluate(P, meth, delta=None, scale=None):
    Blo, Bhi = boxes(P, delta, scale)
    n = len(P['cls'])
    Alo, Ahi, nneg = METHODS[meth](Blo, Bhi, P['Wmax'], n)
    M = total(Alo, P['Wmax'], n)
    ok, signs, mf = rho_ge_1(M)
    nloneg = sum(1 for W in range(1, P['Wmax'] + 1) for r in Alo[W] for z in r if z.m < 0)
    return ok, M, signs, mf, nneg, nloneg


def bisect(pred, lo, hi, steps):
    """pred(lo) True, find the largest t with pred(t) in [lo, hi] (pred assumed monotone), geometric then linear."""
    if not pred(lo):
        return None
    while pred(hi):
        lo, hi = hi, hi * 4
        if hi > 2 ** 40:
            return lo
    for _ in range(steps):
        mid = (lo + hi) / 2
        if pred(mid):
            lo = mid
        else:
            hi = mid
    return lo


def dy_of_float(f):
    n, d = f.as_integer_ratio()
    return Dy(n, -(d.bit_length() - 1))


def fraction_selftest(P):
    """the naive left renewal once more in fractions.Fraction (a second, generic number type), from the same
    brackets; the 144 entries of M must equal the Dy result exactly.  Tests the Dy class, not the mathematics."""
    from fractions import Fraction as Fr

    def fr(z):
        return Fr(z.m) * Fr(2) ** z.e
    Blo, Bhi = boxes(P)
    n, Wmax = len(P['cls']), P['Wmax']
    L = [[[fr(z) for z in r] for r in m] for m in Blo]
    H = [[[fr(z) for z in r] for r in m] for m in Bhi]
    Alo, Ahi = [None] * (Wmax + 1), [None] * (Wmax + 1)
    for W in range(1, Wmax + 1):
        lo = [r[:] for r in L[W]]
        hi = [r[:] for r in H[W]]
        for W1 in range(1, W):
            for a in range(n):
                for b in range(n):
                    lo[a][b] -= sum(max(Ahi[W1][a][k], 0) * H[W - W1][k][b] for k in range(n))
                    hi[a][b] -= sum(max(Alo[W1][a][k], 0) * L[W - W1][k][b] for k in range(n))
        Alo[W], Ahi[W] = lo, hi
    Mf = [[sum(max(Alo[W][a][b], 0) for W in range(1, Wmax + 1)) for b in range(n)] for a in range(n)]
    Md = total(naive_left(Blo, Bhi, Wmax, n)[0], Wmax, n)
    return all(Mf[a][b] == fr(Md[a][b]) for a in range(n) for b in range(n))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('cert')
    ap.add_argument('--reserve', action='store_true')
    ap.add_argument('--methods', default='naive,right,center')
    ap.add_argument('--grid', type=int, default=200)
    ap.add_argument('--steps', type=int, default=14)
    a = ap.parse_args()
    t0 = time.time()
    P = parse(a.cert, a.grid)
    xn, xd = float.fromhex(P['xc']).as_integer_ratio()
    n = len(P['cls'])
    wmax_rel = max(float((P['hi'][k] - P['lo'][k])) / float(P['hi'][k]) for k in P['hi'] if P['hi'][k].m > 0)
    print(f"# file {a.cert}")
    print(f"# x = {P['xc']} = {xn}/{xd}; 1/x = {xd}/{xn} = {xd / xn!r}; floor9(1/x) = {xd * 10 ** 9 // xn}e-9 (exact integer division)")
    print(f"# Wmax = {P['Wmax']}, classes {P['cls']}, {len(P['cert'])} CERT + {len(P['low'])} LOW; hi rounded up to 2^-{a.grid}; "
          f"max relative bracket width {wmax_rel:.4e}")
    t1 = time.time()
    print(f"# self-test of the Dy arithmetic: naive M recomputed in fractions.Fraction equals the Dy result exactly: "
          f"{fraction_selftest(P)} ({time.time() - t1:.1f}s)", flush=True)
    allok = {}
    for meth in a.methods.split(','):
        t1 = time.time()
        ok, M, signs, mf, nneg, nloneg = evaluate(P, meth)
        lam, vf = perron_float(M)
        v50 = [Dy(round(z * 2 ** 50), -50) for z in vf]
        okv, ratv = cw_check(M, v50)
        line = (f"[{meth:6s}] rho(M) >= 1 by leading minors of I - M: {ok}  (first nonpositive minor at order "
                f"{next((k + 1 for k, s in enumerate(signs) if s <= 0), None)}; minors {['%.3e' % z for z in mf]}); "
                f"A^hi<0: {nneg}, A^lo<0: {nloneg}; float rho - 1 = {lam - 1:.4e}; own v (2^-50): M v >= v {okv}, "
                f"min ratio - 1 = {ratv - 1:.4e}")
        if P['V'] and meth == 'naive':
            vV = [dy_of_rational_str(P['V'][c]) for c in P['cls']]
            okV, ratV = cw_check(M, vV)
            line += f"; file V: M v >= v {okV}, min ratio - 1 = {ratV - 1:.4e}"
        print(line + f"  ({time.time() - t1:.1f}s)", flush=True)
        allok[meth] = ok and okv
    if a.reserve:
        for meth in a.methods.split(','):
            t1 = time.time()
            # (a) uniform relative delta, delta = t * 2^-60 (dyadic), t float -> grid
            def pd(t):
                d = dy_of_float(t)
                return evaluate(P, meth, delta=d)[0]
            r = bisect(pd, 1e-16, 1e-15, a.steps)
            # (b) radius scaling s
            def ps(s):
                return evaluate(P, meth, scale=dy_of_float(s))[0]
            s = bisect(ps, 1.0, 2.0, a.steps)
            print(f"[{meth:6s}] reserve (a) uniform relative delta = {r:.4e} ({(r or 0) / wmax_rel:.3g}x the max width); "
                  f"(b) brackets may be {s:.4g}x as wide (radius scaling about the midpoints)  ({time.time() - t1:.0f}s)",
                  flush=True)
    good = [m for m, v in allok.items() if v]
    print(f">>> final step holds for: {good}; {'HOLDS' if good else 'FAILS'}: mu >= {xd}/{xn} >= {xd * 10 ** 9 // xn / 10 ** 9:.9f}"
          f"  (total {time.time() - t0:.0f}s)")
    sys.exit(0 if good else 1)


if __name__ == '__main__':
    main()
