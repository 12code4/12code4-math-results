"""Own exact recomputation of the span-18 Kesten sum (beam referee, Claude, 2026-11-26).

Reads the certificate file and the raw run log, checks that every hex value of the certificate is
the one the program printed (CERT / LOW / XC lines of the run log), then redoes the interval
recursion (R) in exact Fractions without importing bridges_post.py:
  B_1 = x(1+x)/(1-x);  B_l in [P^lo, P^hi + c^hi th/(1-th)] (l < 18);  B_18 >= P^lo (beam);
  A_l^lo = B_l^lo - sum_k A_{l-k}^hi B_k^hi,  A_l^hi = B_l^hi - sum_k max(A_{l-k}^lo, 0) B_k^lo.
Also reports how much slack the certificate has in B_18^lo and in the exact spans.
Usage: python3 referee_beam_kesten.py CERT RUNLOG
"""
import sys
from fractions import Fraction as Q


def H(s):
    return Q(float.fromhex(s))


def read_cert(path):
    xc, rows = None, {}
    for line in open(path):
        if line.startswith('x_c = '):
            xc = line.split()[2]
        w = line.split()
        if w and w[0].isdigit() and int(w[0]) >= 2:
            l = int(w[0])
            if w[2] == '(lower':
                rows[l] = (w[1], None, None, None)
            else:
                rows[l] = (w[1], w[2], w[3], w[4])
    return xc, rows


def read_log(path):
    xc, cert, low = None, {}, {}
    for line in open(path):
        w = line.split('#')[0].split()
        if not w:
            continue
        if w[0] == 'XC':
            xc = w[2]
        elif w[0] == 'CERT':
            cert[int(w[2])] = (w[3], w[4], w[5], w[6])
        elif w[0] == 'LOW':
            low[int(w[2])] = w[3]
    return xc, cert, low


def kesten(X, Blo, Bhi, L):
    Alo, Ahi = {}, {}
    for l in range(1, L + 1):
        Alo[l] = Blo[l] - sum(Ahi[l - k] * Bhi[k] for k in range(1, l))
        if l < L:
            Ahi[l] = Bhi[l] - sum(max(Alo[l - k], Q(0)) * Blo[k] for k in range(1, l))
    return sum(Alo.values()), Alo, Ahi


def main():
    cxc, rows = read_cert(sys.argv[1])
    lxc, cert, low = read_log(sys.argv[2])
    L = max(rows)
    same = (float.fromhex(cxc) == float.fromhex(lxc))
    for l in range(2, L):
        same &= tuple(float.fromhex(v) for v in rows[l]) == tuple(float.fromhex(v) for v in cert[l])
    same &= float.fromhex(rows[L][0]) == float.fromhex(low[L]) and rows[L][1] is None and L not in cert
    print(f"certificate hex values == run-log CERT/LOW/XC lines: {same}")
    X = H(cxc)
    B1 = X * (1 + X) / (1 - X)
    Blo, Bhi = {1: B1}, {1: B1}
    for l in range(2, L):
        lo, phi, chi, th = (H(v) for v in rows[l])
        assert 0 <= th < 1
        Blo[l], Bhi[l] = lo, phi + chi * th / (1 - th)
        assert Blo[l] <= Bhi[l]
    Blo[L], Bhi[L] = H(rows[L][0]), None
    s, Alo, Ahi = kesten(X, Blo, Bhi, L)
    print(f"x_c = {X} ; 1/x_c = {float(1 / X):.15f}")
    print(f"sum_l A_l^lo - 1 = {float(s - 1):.12e}   (>= 0: {s >= 1})  exact numerator sign check: {(s - 1).numerator > 0}")
    print(f"A_{L}^lo = {float(Alo[L]):.12e};  B_{L}^lo = {float(Blo[L]):.17g}")
    # slack: the sum is affine in B_L^lo with slope 1
    print(f"slack in B_{L}^lo: absolute {float(s - 1):.4e}, relative {float((s - 1) / Blo[L]):.4e}")
    # slack in the exact spans: widen every [B_l^lo, B_l^hi], l < L, by a uniform relative eps (bisection)
    lo_e, hi_e = Q(0), Q(1, 10 ** 4)
    for _ in range(60):
        e = (lo_e + hi_e) / 2
        bl = {l: (Blo[l] * (1 - e) if l >= 2 and l < L else Blo[l]) for l in Blo}
        bh = {l: (Bhi[l] * (1 + e) if l >= 2 and l < L else Bhi[l]) for l in Bhi}
        if kesten(X, bl, bh, L)[0] >= 1:
            lo_e = e
        else:
            hi_e = e
    w = max(float((Bhi[l] - Blo[l]) / Blo[l]) for l in range(2, L))
    print(f"tolerated extra uniform relative widening of the exact spans 2..{L-1}: {float(lo_e):.3e} "
          f"(their own max relative width {w:.2e})")
    print('KESTEN OK' if same and s >= 1 else 'KESTEN FAILURE')


if __name__ == '__main__':
    main()
