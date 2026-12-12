#!/usr/bin/env python3
"""Turn certified enclosures of Lambda_L (output of hc3_cyl) into bounds on W(hc,3).

Theorem (notes/method.md): (Lambda_{L+2}/Lambda_L)^{1/2} <= W <= Lambda_L^{1/L}.
Reads the hex-float columns (exact doubles) and uses mpmath interval arithmetic
at 60 digits; upper bounds are rounded up and lower bounds down when printed.
"""
import sys
from mpmath import iv, mp, mpf

iv.dps = 60
mp.dps = 60

def load(path):
    d = {}
    for line in open(path):
        p = line.split()
        if len(p) < 7:
            continue
        n = int(p[0])
        d[n] = (mpf(float.fromhex(p[5])), mpf(float.fromhex(p[6])))
    return d

def fmt_down(x, k=12):
    s = mp.nstr(x, 40)
    q = mpf(10) ** -k
    return mp.nstr(mp.floor(x / q) * q, k + 2)

def fmt_up(x, k=12):
    q = mpf(10) ** -k
    return mp.nstr(mp.ceil(x / q) * q, k + 2)

if __name__ == "__main__":
    d = load(sys.argv[1] if len(sys.argv) > 1 else "results/hc3/cyl_bounds.txt")
    best_up, best_lo = None, None
    print(f"{'L':>3} {'upper Lambda_L^(1/L)':>18} {'lower sqrt(Lambda_L/Lambda_(L-2))':>34}")
    for n in sorted(d):
        lo, hi = d[n]
        L = 2 * n
        up = iv.mpf(hi) ** (iv.mpf(1) / L)
        upv = mpf(up.b)
        line = f"{L:>3} {fmt_up(upv)}"
        if best_up is None or upv < best_up:
            best_up = upv
        if n - 1 in d:
            low = iv.sqrt(iv.mpf(lo) / iv.mpf(d[n - 1][1]))
            lov = mpf(low.a)
            line += f"   {fmt_down(lov)}"
            if best_lo is None or lov > best_lo:
                best_lo = lov
        print(line)
    print(f"\nCertified: {fmt_down(best_lo)} <= W(hc,3) <= {fmt_up(best_up)}")
    print(f"width {mp.nstr(best_up - best_lo, 6)}")
