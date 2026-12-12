#!/usr/bin/env python3
"""Stand-alone exact check of a Z^2 (or triangular) bridge certificate.

Standard library only. Reads a certificate file written by bridges_post.py /
bridges_tri_post.py, rebuilds every enclosure in exact rationals and checks
Kesten's criterion  sum_{l<=L} A_l^lo(x_c) >= 1, which gives mu >= 1/x_c.

usage: python3 -I check_z2_cert.py CERT [--tri]
"""
import sys
from fractions import Fraction as F


def hexf(s):
    return F(float.fromhex(s))


def main(path, tri):
    xc = None
    lo, hi = {}, {}
    for line in open(path):
        t = line.split()
        if not t or t[0].startswith('#'):
            continue
        if t[0] == 'x_c' and xc is None:
            xc = F(t[4]) if len(t) > 4 and '/' in t[4] else hexf(t[2])
            continue
        if not t[0].isdigit():
            continue
        l = int(t[0])
        if l == 1:
            continue
        lo[l] = hexf(t[1])
        if t[2] == '(lower':
            hi[l] = None  # top span: lower bound only
        else:
            P, c, th = hexf(t[2]), hexf(t[3]), hexf(t[4])
            assert 0 <= th < 1
            hi[l] = P + c * th / (1 - th)
            assert hi[l] >= lo[l]
    assert xc is not None and 0 < xc < 1
    b1 = (2 if tri else 1) * xc * (1 + xc) / (1 - xc)
    lo[1] = hi[1] = b1
    L = max(lo)
    assert sorted(lo) == list(range(1, L + 1))
    assert all(hi[l] is not None for l in range(1, L)), 'only the top span may be lower-only'
    Alo, Ahi = {}, {}
    for l in range(1, L + 1):
        Alo[l] = lo[l] - sum(Ahi[j] * hi[l - j] for j in range(1, l))
        if hi[l] is not None:
            Ahi[l] = hi[l] - sum(max(Alo[j], 0) * lo[l - j] for j in range(1, l))
    s = sum(Alo.values())
    ok = s >= 1
    inv = 1 / xc
    floor9 = (inv.numerator * 10**9 // inv.denominator)
    print(f'{path}: L={L}  sum A_lo - 1 = {float(s - 1):.7e}  ->  '
          f'{"HOLDS" if ok else "FAILS"}: mu >= {floor9 // 10**9}.{floor9 % 10**9:09d}')
    return ok


if __name__ == '__main__':
    args = [a for a in sys.argv[1:] if not a.startswith('--')]
    sys.exit(0 if all(main(p, '--tri' in sys.argv) for p in args) else 1)
