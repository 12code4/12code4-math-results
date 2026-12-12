"""Referee check for 2-class certificates (3^3.4^2), written from scratch (referee, 2026-11-28).

Imports nothing from the repository. For a certificate file (XC / CERT / LOW lines) with C = 2 start classes:
  * B brackets: CERT i W j Plo Phi chi theta -> [Plo, Phi + chi*theta/(1-theta)] (W < Wmax); LOW i W j lo (W = Wmax).
  * A^lo by the left interval renewal (first renewal point) and, separately, by the right one (last renewal point):
      A^lo_W = B^lo_W - sum_{0<W'<W} A^hi_W' B^hi_{W-W'}      (left;  right: B^hi_W' A^hi_{W-W'})
      A^hi_W = B^hi_W - sum_{0<W'<W} max(A^lo_W',0) B^lo_{W-W'} (left;  right: B^lo_W' max(A^lo_{W-W'},0))
    with matrix products over the end class; A^hi is only needed for W < Wmax.
  * M = sum_W max(A^lo_W, 0) (2x2, entrywise).
  * Final step WITHOUT a Perron vector: for a nonnegative 2x2 matrix, rho(M) >= 1 iff m00 >= 1 or m11 >= 1 or
    det(I - M) = (1-m00)(1-m11) - m01 m10 <= 0  [char. polynomial p(l) = (l-m00)(l-m11) - m01 m10; if both
    m_ii < 1 then 1 lies right of the vertex (m00+m11)/2, so p(1) <= 0 iff the larger root is >= 1].
  * Exact bisection (Fractions) for the largest uniform relative delta with which every bracket [lo, hi] may be
    replaced by [lo(1-delta), hi(1+delta)] (top: lo(1-delta)) and rho(M) >= 1 still holds: a reserve that does not
    depend on any vector (so it is the 'true' robustness of the left/right renewal step).
Usage: python3 det2.py CERT
"""
import sys
from fractions import Fraction as F


def load(fn):
    xc, cert, low = [], {}, {}
    for line in open(fn):
        t = line.split()
        if not t:
            continue
        if t[0] == 'XC':
            xc.append(t[1])
        elif t[0] == 'CERT':
            k = (int(t[1]), int(t[2]), int(t[3]))
            assert k not in cert
            cert[k] = [F(float.fromhex(s)) for s in t[4:8]]
        elif t[0] == 'LOW':
            k = (int(t[1]), int(t[2]), int(t[3]))
            assert k not in low
            low[k] = F(float.fromhex(t[4]))
    assert len(xc) == 1
    return xc[0], cert, low


def brackets(cert, low, d):
    lo, hi = {}, {}
    for k, (plo, phi, chi, th) in cert.items():
        assert 0 <= plo <= phi and chi >= 0 and 0 <= th < 1
        lo[k] = plo * (1 - d)
        hi[k] = (phi + chi * th / (1 - th)) * (1 + d)
    for k, v in low.items():
        assert v >= 0
        lo[k] = v * (1 - d)
    return lo, hi


def mat(dct, W, C):
    return [[dct.get((i, W, j), F(0)) for j in range(C)] for i in range(C)]


def mul(X, Y):
    C = len(X)
    return [[sum(X[i][k] * Y[k][j] for k in range(C)) for j in range(C)] for i in range(C)]


def renew(lo, hi, Wmax, C, side):
    Alo, Ahi = {}, {}
    pos = lambda X: [[max(e, F(0)) for e in r] for r in X]
    for W in range(1, Wmax + 1):
        L = mat(lo, W, C)
        H = mat(hi, W, C) if W < Wmax else None
        for Wp in range(1, W):
            if side == 'left':
                P = mul(Ahi[Wp], mat(hi, W - Wp, C))
                Q = mul(pos(Alo[Wp]), mat(lo, W - Wp, C)) if H else None
            else:
                P = mul(mat(hi, Wp, C), Ahi[W - Wp])
                Q = mul(mat(lo, Wp, C), pos(Alo[W - Wp])) if H else None
            L = [[L[i][j] - P[i][j] for j in range(C)] for i in range(C)]
            if H:
                H = [[H[i][j] - Q[i][j] for j in range(C)] for i in range(C)]
        Alo[W] = L
        if H:
            Ahi[W] = H
    M = [[sum(max(Alo[W][i][j], F(0)) for W in Alo) for j in range(C)] for i in range(C)]
    neg = sum(1 for W in Alo for r in Alo[W] for e in r if e < 0)
    return M, neg


def rho_ge1(M):
    (a, b), (c, d) = M
    if a >= 1 or d >= 1:
        return True, None
    det = (1 - a) * (1 - d) - b * c
    return det <= 0, det


def main():
    fn = sys.argv[1]
    xh, cert, low = load(fn)
    x = F(float.fromhex(xh))
    keys = list(cert) + list(low)
    C = 1 + max(max(k[0], k[2]) for k in keys)
    Wmax = max(k[1] for k in keys)
    assert all(k[1] < Wmax for k in cert) and all(k[1] == Wmax for k in low) and C == 2
    print(f'# {fn}: XC {xh} = {x.numerator}/{x.denominator}; 1/x = {x.denominator}/{x.numerator} = {float(1 / x):.13f}')
    print(f'# Wmax = {Wmax}, C = {C}, {len(cert)} CERT + {len(low)} LOW; keys per W: '
          + ' '.join(f'{W}:{sorted((i, j) for (i, w, j) in keys if w == W)}' for W in (1, 2, Wmax)))
    widths = [(cert[k][1] + cert[k][2] * cert[k][3] / (1 - cert[k][3]) - cert[k][0]) / cert[k][0] for k in cert]
    mw = max(widths)
    print(f'# max relative bracket width {float(mw):.4e}')
    ok_all = True
    for side in ('left', 'right'):
        lo, hi = brackets(cert, low, F(0))
        M, neg = renew(lo, hi, Wmax, C, side)
        ok, det = rho_ge1(M)
        ok_all &= ok
        (a, b), (c, d) = M
        tr, dt = a + d, a * d - b * c
        rho = (float(tr) + (float(tr) ** 2 - 4 * float(dt)) ** 0.5) / 2
        print(f'{side:5s}: M = [[{float(a):.15f}, {float(b):.15f}], [{float(c):.15f}, {float(d):.15f}]], '
              f'A^lo<0 entries {neg}; det(I-M) = {float(det):.6e} (<= 0: {ok}); float rho - 1 = {rho - 1:.4e}')
        # vector-free reserve by exact bisection on a log grid
        good, bad = F(0), F(1, 10)
        for _ in range(60):
            mid = (good + bad) / 2
            lo, hi = brackets(cert, low, mid)
            if rho_ge1(renew(lo, hi, Wmax, C, side)[0])[0]:
                good = mid
            else:
                bad = mid
            if bad - good < good * F(1, 1000):
                break
        print(f'{side:5s}: vector-free reserve delta in [{float(good):.4e}, {float(bad):.4e}] = {float(good / mw):.1f}x widths')
    ten9 = 10 ** 9
    fl = (x.denominator * ten9) // x.numerator
    print(f'BOUND mu >= {x.denominator}/{x.numerator} >= {fl // ten9}.{fl % ten9:09d}; VERDICT {"HOLDS" if ok_all else "FAILS"}')


main()
