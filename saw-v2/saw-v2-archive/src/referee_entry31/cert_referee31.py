"""Referee of Entry 31 (Claude, 2026-11-26): my own exact re-check of a merged bridges_per certificate file.

Written from the mathematics of Theorem M / Lemma C / Theorem B' only; imports nothing from the repository.
  * parse XC / CERT i W j Plo Phi chi theta (W < Wmax) / LOW i W j Plo (W = Wmax), refuse duplicates and
    mixed x;
  * COMPLETENESS (not done by the three existing checkers, which read a missing key as 0): for every start
    class i and every W < Wmax with at least one bridge, the row (i, W, .) must be present; --expect FILE gives
    the set of (i, W, j) with b_{n,W}^{ij} != 0 for some n (SER lines of an independent count), and every such
    key with W < Wmax must have a CERT line;
  * naive interval renewal  A^lo_W = B^lo_W - sum A^hi B^hi,  A^hi_W = B^hi_W - sum max(A^lo,0) B^lo;
  * centered step (Lemma C), written independently: Bm = midpoint, R = radius, Gm = (I + Bm)^{-1} mod z^Wmax
    computed by  Gm_W = -sum_{b=1..W} Bm_b Gm_{W-b},  D_W = sum_{a+b+c=W, b>=1} (|Gm_a| + D_a) R_b |Gm_c|,
    A_W in [-Gm_W - D_W, -Gm_W + D_W] for W < Wmax, A^lo_Wmax = B^lo_Wmax - sum (-Gm_W' + D_W') B^hi_{Wmax-W'};
  * M = sum_W max(A^lo_W, 0); an exact v (2^-64-rounded float Perron vector) with M v >= v.
  * diagnostics: the top-span coefficient (B_Wmax enters A^lo_Wmax with +1, and nowhere else - checked
    numerically by perturbing the LOW lines: every other A^lo_W must be unchanged); the class-2 top row set to 0
    (Entry 28's situation); and the largest uniform relative deficit on the LOW lines of one start class that
    the certificate survives.
Usage: python3 cert_referee31.py CERTFILE [--expect SERFILE ...]
"""
import math
import sys
from fractions import Fraction as Q


def hx(s):
    return Q(float.fromhex(s))


def parse(fn):
    cert, low, xc = {}, {}, None
    for line in open(fn):
        t = line.split()
        if not t:
            continue
        if t[0] == 'XC':
            assert xc is None or hx(t[1]) == xc
            xc = hx(t[1])
        elif t[0] == 'CERT':
            k = (int(t[1]), int(t[2]), int(t[3]))
            assert k not in cert, k
            cert[k] = tuple(hx(z) for z in t[4:8])
        elif t[0] == 'LOW':
            k = (int(t[1]), int(t[2]), int(t[3]))
            assert k not in low, k
            low[k] = hx(t[4])
    return cert, low, xc


def zero(n):
    return [[Q(0)] * n for _ in range(n)]


def mm(X, Y):
    n = len(X)
    return [[sum(X[a][k] * Y[k][b] for k in range(n)) for b in range(n)] for a in range(n)]


def build(cert, low, Wmax, cls, lowscale=None):
    n = len(cls)
    ix = {c: a for a, c in enumerate(cls)}
    Blo = [zero(n) for _ in range(Wmax + 1)]
    Bhi = [zero(n) for _ in range(Wmax + 1)]
    for (i, W, j), (plo, phi, chi, th) in cert.items():
        assert W < Wmax and 0 <= th < 1 and 0 <= plo <= phi and chi >= 0
        Blo[W][ix[i]][ix[j]] = plo
        Bhi[W][ix[i]][ix[j]] = phi + chi * th / (1 - th)
    for (i, W, j), plo in low.items():
        assert W == Wmax and plo >= 0
        s = lowscale.get(i, Q(1)) if lowscale else Q(1)
        Blo[W][ix[i]][ix[j]] = plo * s
    return Blo, Bhi


def naive(Blo, Bhi, Wmax):
    n = len(Blo[1])
    Alo, Ahi = [None] * (Wmax + 1), [None] * (Wmax + 1)
    for W in range(1, Wmax + 1):
        lo = [r[:] for r in Blo[W]]
        hi = [r[:] for r in Bhi[W]]
        for W1 in range(1, W):
            P1 = mm(Ahi[W1], Bhi[W - W1])
            P2 = mm([[max(z, Q(0)) for z in r] for r in Alo[W1]], Blo[W - W1])
            for a in range(n):
                for b in range(n):
                    lo[a][b] -= P1[a][b]
                    hi[a][b] -= P2[a][b]
        Alo[W], Ahi[W] = lo, (hi if W < Wmax else None)
    return Alo


def centered(Blo, Bhi, Wmax):
    n = len(Blo[1])
    Bm = [[[(Blo[W][a][b] + Bhi[W][a][b]) / 2 for b in range(n)] for a in range(n)] for W in range(Wmax)]
    R = [[[(Bhi[W][a][b] - Blo[W][a][b]) / 2 for b in range(n)] for a in range(n)] for W in range(Wmax)]
    Gm = [None] * Wmax
    Gm[0] = [[Q(int(a == b)) for b in range(n)] for a in range(n)]
    for W in range(1, Wmax):
        S = zero(n)
        for b in range(1, W + 1):
            P = mm(Bm[b], Gm[W - b])
            S = [[S[a][c] - P[a][c] for c in range(n)] for a in range(n)]
        Gm[W] = S
    aG = [[[abs(z) for z in r] for r in g] for g in Gm]
    D = [zero(n) for _ in range(Wmax)]
    for W in range(1, Wmax):
        S = zero(n)
        for a in range(W):
            L = [[aG[a][p][q] + D[a][p][q] for q in range(n)] for p in range(n)]
            for b in range(1, W - a + 1):
                P = mm(mm(L, R[b]), aG[W - a - b])
                S = [[S[p][q] + P[p][q] for q in range(n)] for p in range(n)]
        D[W] = S
    Alo = [None] * (Wmax + 1)
    Ahi = [None] * (Wmax + 1)
    for W in range(1, Wmax):
        Alo[W] = [[-Gm[W][a][b] - D[W][a][b] for b in range(n)] for a in range(n)]
        Ahi[W] = [[-Gm[W][a][b] + D[W][a][b] for b in range(n)] for a in range(n)]
    top = [r[:] for r in Blo[Wmax]]
    for W1 in range(1, Wmax):
        P = mm(Ahi[W1], Bhi[Wmax - W1])
        top = [[top[a][b] - P[a][b] for b in range(n)] for a in range(n)]
    Alo[Wmax] = top
    return Alo


def Msum(Alo, Wmax):
    n = len(Alo[1])
    return [[sum(max(Alo[W][a][b], Q(0)) for W in range(1, Wmax + 1)) for b in range(n)] for a in range(n)]


def vec(M):
    n = len(M)
    v = [1.0] * n
    Mf = [[float(z) for z in r] for r in M]
    for _ in range(5000):
        w = [v[a] + sum(Mf[a][b] * v[b] for b in range(n)) for a in range(n)]
        s = sum(w)
        v = [z / s for z in w]
    return [Q(round(z * 2 ** 64), 2 ** 64) for z in v]


def ratio(M, v):
    n = len(M)
    Mv = [sum(M[a][b] * v[b] for b in range(n)) for a in range(n)]
    ok = all(z >= 0 for z in v) and any(z > 0 for z in v) and all(Mv[a] >= v[a] for a in range(n))
    return ok, min(Mv[a] / v[a] for a in range(n) if v[a] > 0)


def certifies(Alo, Wmax):
    M = Msum(Alo, Wmax)
    return ratio(M, vec(M))


def main():
    fn = sys.argv[1]
    exp = [sys.argv[k + 1] for k in range(len(sys.argv)) if sys.argv[k] == '--expect']
    cert, low, xc = parse(fn)
    Wmax = max(W for (_, W, _) in list(cert) + list(low))
    cls = sorted({k[0] for k in list(cert) + list(low)} | {k[2] for k in list(cert) + list(low)})
    print(f'file {fn.split("/")[-1]}: Wmax = {Wmax}, classes {cls}, {len(cert)} CERT, {len(low)} LOW')
    # completeness
    rows = {(i, W) for (i, W, _) in cert}
    miss = [(i, W) for i in cls for W in range(1, Wmax) if (i, W) not in rows]
    print(f'  completeness: start-class rows (i, W < Wmax) missing: {miss if miss else "none"}; '
          f'top rows present for classes {sorted({i for (i, _, _) in low})}')
    for e in exp:
        need = set()
        for line in open(e):
            t = line.split()
            if t and t[0] == 'SER' and any(int(z) for z in t[4:]):
                need.add((int(t[1]), int(t[2]), int(t[3])))
        lack = sorted(k for k in need if k[1] < Wmax and k not in cert)
        extra = sorted(k for k in cert if k[1] <= max(W for (_, W, _) in need) and k not in need)
        print(f'  expected nonzero keys from {e.split("/")[-1]} (W <= {max(W for (_, W, _) in need)}): {len(need)}; '
              f'missing CERT: {lack if lack else "none"}; CERT keys not in the series: {len(extra)}')
    inv = 1 / xc
    print(f'  x = {xc.numerator}/{xc.denominator};  1/x = {inv.numerator}/{inv.denominator} = {float(inv)!r}; '
          f'floor9 = {math.floor(inv * 10 ** 9)}e-9')
    Blo, Bhi = build(cert, low, Wmax, cls)
    res = {}
    for name, f in (('naive', naive), ('centered', centered)):
        Alo = f(Blo, Bhi, Wmax)
        M = Msum(Alo, Wmax)
        v = vec(M)
        ok, r = ratio(M, v)
        res[name] = Alo
        print(f'  [{name:8s}] M v >= v exactly: {ok}; min ratio - 1 = {float(r - 1):.6e}; v = {[str(z) for z in v]}')
        # top-span linearity: scaling the LOW lines changes only A^lo_Wmax, by exactly the change in B^lo_Wmax
        Blo2, _ = build(cert, low, Wmax, cls, {i: Q(1, 2) for i in cls})
        Alo2 = f(Blo2, Bhi, Wmax)
        same = all(Alo2[W] == Alo[W] for W in range(1, Wmax))
        lin = all(Alo[Wmax][a][b] - Alo2[Wmax][a][b] == Blo[Wmax][a][b] - Blo2[Wmax][a][b]
                  for a in range(len(cls)) for b in range(len(cls)))
        print(f'             B_Wmax enters only A_Wmax (A^lo_W, W < Wmax, unchanged when LOW lines are halved): {same}; '
              f'with coefficient +1 entrywise: {lin}')
        # class rows: drop each class's top row.  By the linearity just verified, A^lo_W (W < Wmax) does not
        # depend on the LOW lines and A^lo_Wmax moves by exactly the change of B^lo_Wmax, so only the top is redone.
        def with_low(scale):
            B4, _ = build(cert, low, Wmax, cls, scale)
            A4 = list(Alo[:Wmax]) + [[[Alo[Wmax][a][b] + B4[Wmax][a][b] - Blo[Wmax][a][b] for b in range(len(cls))]
                                      for a in range(len(cls))]]
            return certifies(A4, Wmax)
        for i in cls:
            if not any(k[0] == i for k in low):
                continue
            ok3, r3 = with_low({i: Q(0)})
            lo_, hi_ = Q(0), Q(1)
            for _ in range(30):
                mid = (lo_ + hi_) / 2
                if with_low({i: 1 - mid})[0]:
                    lo_ = mid
                else:
                    hi_ = mid
            print(f'             class-{i} top row set to 0: certifies {ok3} (ratio - 1 = {float(r3 - 1):.4e}); '
                  f'tolerated relative deficit on the class-{i} LOW lines: {float(lo_):.4e}')
    top = [(cls[a], cls[b], float(res['centered'][Wmax][a][b])) for a in range(len(cls)) for b in range(len(cls))
           if res['centered'][Wmax][a][b] > 0]
    print(f'  centered A^lo_Wmax positive entries (i, j, value): {top}')


if __name__ == '__main__':
    main()
