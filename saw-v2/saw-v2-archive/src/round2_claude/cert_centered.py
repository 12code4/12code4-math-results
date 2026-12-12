"""Centered-form (resolvent) exact checker for bridges_per certificate files (Claude, round 2, 2026-11-26).

Written from scratch; imports nothing from the repository.  Input: the bridges_per certificate format
  XC hex / CERT i W j Plo Phi chi theta (W < Wmax) / LOW i W j Plo (W = Wmax)
(several files may be given; their CERT/LOW lines are merged, so per-start-class runs can be combined;
all files must carry the same XC; duplicate keys must agree exactly).

Mathematics (notes/saw-round2-2026-11-claude.md, Section 1).  B(z) = sum_W B_W z^W, G = (I+B)^{-1} mod z^Wmax,
A = I - G, so A_W = B_W - sum_{0<W'<W} A_W' B_{W-W'} (the renewal of Theorem M).  For an exact point Bt in the
bracket box, |B_W - Bt_W| <= R_W entrywise (W < Wmax), the resolvent identity G - Gt = -G (B - Bt) Gt gives
   |G_W - Gt_W| <= D_W := sum_{a+b+c=W, b>=1} (|Gt_a| + D_a) R_b |Gt_c|      (D_0 = 0),
so A_W in [At_W - D_W, At_W + D_W] (W < Wmax).  The top span enters A_Wmax linearly:
   A_Wmax >= B^lo_Wmax - sum_{0<W'<Wmax} (At_W' + D_W') B^hi_{Wmax-W'}.
Since every A_W >= 0 (irreducible-bridge series), M := sum_W max(A^lo_W, 0) <= sum_W A_W entrywise, and
M v >= v for some v >= 0, v != 0 gives rho >= 1, i.e. mu >= 1/x.
All arithmetic is exact (fractions.Fraction).  The naive interval renewal (as in bridges_per_post.py and the
Fable checker) is also computed, for comparison.
Reserve: the largest uniform relative extra error delta on every bracket endpoint (lo*(1-delta), hi*(1+delta))
for which M v >= v still holds, with the Perron vector of the unperturbed M or of the perturbed M (both
rounded to 2^-60; the Fable checker's convention), found by bisection (to ~2^-24 relative); reported for
both renewals.
Usage: python3 cert_centered.py [--no-naive] FILE [FILE ...]
"""
import math
import sys
from fractions import Fraction as F


def hexf(s):
    return F(float.fromhex(s))


def parse(files):
    cert, low, xc, xhex, hdr = {}, {}, None, None, []
    for fn in files:
        for line in open(fn, encoding='utf-8', errors='replace'):
            t = line.split()
            if not t:
                continue
            if t[0] == 'XC':
                x = hexf(t[1])
                assert xc is None or x == xc, 'files at different x'
                xc, xhex = x, t[1]
            elif t[0] == 'CERT':
                k = (int(t[1]), int(t[2]), int(t[3]))
                v = tuple(hexf(z) for z in t[4:8])
                assert k not in cert or cert[k] == v, ('conflicting CERT', k)
                cert[k] = v
            elif t[0] == 'LOW':
                k = (int(t[1]), int(t[2]), int(t[3]))
                v = hexf(t[4])
                assert k not in low or low[k] == v, ('conflicting LOW', k)
                low[k] = v
            elif line.startswith('# bridges_per:'):
                hdr.append(line.strip())
    Wmax = max(W for (_, W, _) in list(cert) + list(low))
    assert all(W < Wmax for (_, W, _) in cert) and all(W == Wmax for (_, W, _) in low)
    cls = sorted({k[0] for k in list(cert) + list(low)} | {k[2] for k in list(cert) + list(low)})
    return cert, low, xc, xhex, Wmax, cls, hdr


def mat(n):
    return [[F(0)] * n for _ in range(n)]


def mul(X, Y):
    n = len(X)
    return [[sum(X[a][k] * Y[k][b] for k in range(n)) for b in range(n)] for a in range(n)]


def add(X, Y):
    return [[X[a][b] + Y[a][b] for b in range(len(X))] for a in range(len(X))]


def absm(X):
    return [[abs(z) for z in r] for r in X]


def boxes(cert, low, Wmax, cls, delta):
    n = len(cls)
    ix = {c: a for a, c in enumerate(cls)}
    Blo = [mat(n) for _ in range(Wmax + 1)]
    Bhi = [mat(n) for _ in range(Wmax + 1)]
    for (i, W, j), (Plo, Phi, chi, th) in cert.items():
        assert 0 <= th < 1 and 0 <= Plo <= Phi and chi >= 0
        Blo[W][ix[i]][ix[j]] = Plo * (1 - delta)
        Bhi[W][ix[i]][ix[j]] = (Phi + chi * th / (1 - th)) * (1 + delta)
    for (i, W, j), Plo in low.items():
        Blo[W][ix[i]][ix[j]] = Plo * (1 - delta)
    return Blo, Bhi


def centered(Blo, Bhi, Wmax, n):
    Bt = [[[(Blo[W][a][b] + Bhi[W][a][b]) / 2 for b in range(n)] for a in range(n)] for W in range(Wmax + 1)]
    R = [[[(Bhi[W][a][b] - Blo[W][a][b]) / 2 for b in range(n)] for a in range(n)] for W in range(Wmax + 1)]
    I = mat(n)
    for a in range(n):
        I[a][a] = F(1)
    # Gt = (I + Bt)^{-1} mod z^Wmax:  Gt_0 = I, Gt_W = - sum_{b=1..W} Bt_b Gt_{W-b}
    Gt = [I] + [None] * (Wmax - 1)
    for W in range(1, Wmax):
        S = mat(n)
        for b in range(1, W + 1):
            S = add(S, mul(Bt[b], Gt[W - b]))
        Gt[W] = [[-z for z in r] for r in S]
    aG = [absm(g) for g in Gt]
    D = [mat(n) for _ in range(Wmax)]
    for W in range(1, Wmax):
        S = mat(n)
        for a in range(0, W):
            left = add(aG[a], D[a])
            for b in range(1, W - a + 1):
                c = W - a - b
                S = add(S, mul(mul(left, R[b]), aG[c]))
        D[W] = S
    Alo, Ahi = [None] * (Wmax + 1), [None] * (Wmax + 1)
    for W in range(1, Wmax):
        At = [[-z for z in r] for r in Gt[W]]
        Alo[W] = [[At[a][b] - D[W][a][b] for b in range(n)] for a in range(n)]
        Ahi[W] = [[At[a][b] + D[W][a][b] for b in range(n)] for a in range(n)]
    S = mat(n)
    for W1 in range(1, Wmax):
        S = add(S, mul(Ahi[W1], Bhi[Wmax - W1]))
    Alo[Wmax] = [[Blo[Wmax][a][b] - S[a][b] for b in range(n)] for a in range(n)]
    return Alo, Ahi


def naive(Blo, Bhi, Wmax, n):
    Alo, Ahi = [None] * (Wmax + 1), [None] * (Wmax + 1)
    for W in range(1, Wmax + 1):
        lo = [r[:] for r in Blo[W]]
        hi = [r[:] for r in Bhi[W]] if W < Wmax else None
        for W1 in range(1, W):
            P = mul(Ahi[W1], Bhi[W - W1])
            lo = [[lo[a][b] - P[a][b] for b in range(n)] for a in range(n)]
            if hi is not None:
                Q = mul([[max(z, F(0)) for z in r] for r in Alo[W1]], Blo[W - W1])
                hi = [[hi[a][b] - Q[a][b] for b in range(n)] for a in range(n)]
        Alo[W], Ahi[W] = lo, hi
    return Alo, Ahi


def total(Alo, Wmax, n):
    M = mat(n)
    for W in range(1, Wmax + 1):
        M = add(M, [[max(z, F(0)) for z in r] for r in Alo[W]])
    return M


def perron(M, iters=4000):
    n = len(M)
    Mf = [[float(z) for z in r] for r in M]
    v = [1.0] * n
    for _ in range(iters):
        w = [v[a] + sum(Mf[a][b] * v[b] for b in range(n)) for a in range(n)]
        s = sum(w)
        v = [z / s for z in w]
    return [F(round(z * 2 ** 60), 2 ** 60) for z in v]


def check(M, v):
    n = len(M)
    Mv = [sum(M[a][b] * v[b] for b in range(n)) for a in range(n)]
    ok = all(z >= 0 for z in v) and any(z > 0 for z in v) and all(Mv[a] >= v[a] for a in range(n))
    ratio = min(Mv[a] / v[a] for a in range(n) if v[a] > 0)
    return ok, ratio


def reserve(cert, low, Wmax, cls, method, v):
    n = len(cls)

    def ok(d):
        Blo, Bhi = boxes(cert, low, Wmax, cls, d)
        Alo, _ = method(Blo, Bhi, Wmax, n)
        M = total(Alo, Wmax, n)
        return check(M, v)[0] or check(M, perron(M))[0]
    if not ok(F(0)):
        return F(0)
    lo, hi = F(0), F(1, 10 ** 18)
    while ok(hi):
        lo, hi = hi, hi * 10
        if hi > 1:
            return lo
    for _ in range(24):
        mid = (lo + hi) / 2
        if ok(mid):
            lo = mid
        else:
            hi = mid
    return lo


def main():
    args = sys.argv[1:]
    do_naive = '--no-naive' not in args
    files = [a for a in args if not a.startswith('--')]
    cert, low, xc, xhex, Wmax, cls, hdr = parse(files)
    n = len(cls)
    for h in hdr:
        print('  ', h)
    Blo, Bhi = boxes(cert, low, Wmax, cls, F(0))
    width = max(((Bhi[W][a][b] - Blo[W][a][b]) / Bhi[W][a][b] for W in range(1, Wmax) for a in range(n) for b in range(n) if Bhi[W][a][b] > 0))
    inv = 1 / xc
    print(f'   x = {xhex} = {xc.numerator}/{xc.denominator}; 1/x = {inv.numerator}/{inv.denominator} = {float(inv)!r}')
    print(f'   floor9(1/x) = {math.floor(inv * 10 ** 9)}e-9 (exact);  Wmax = {Wmax}; classes {cls}; {len(cert)} CERT + {len(low)} LOW')
    print(f'   max relative bracket width (W < Wmax) = {float(width):.3e}')
    allok = True
    for name, meth in (('centered', centered), ('naive', naive)):
        if name == 'naive' and not do_naive:
            continue
        Alo, _ = meth(Blo, Bhi, Wmax, n)
        M = total(Alo, Wmax, n)
        v = perron(M)
        ok, ratio = check(M, v)
        neg = sum(1 for W in range(1, Wmax + 1) for r in Alo[W] for z in r if z < 0)
        res = reserve(cert, low, Wmax, cls, meth, v) if ok else F(0)
        print(f'   [{name:8s}] M v >= v exactly: {ok};  min ratio - 1 = {float(ratio - 1):.4e};  A^lo<0 entries: {neg};  '
              f'reserve delta = {float(res):.3e} ({float(res / width):.1f}x widths)')
        if name == 'centered':
            allok = ok
            print('   centered certificate vector v = [' + ', '.join(f'{z.numerator}/{z.denominator}' for z in v) + ']')
    print(f'   >>> {"HOLDS" if allok else "FAILS"} (centered): mu >= 1/x >= {math.floor(inv * 10 ** 9) / 10 ** 9:.9f}')
    sys.exit(0 if allok else 1)


if __name__ == '__main__':
    main()
