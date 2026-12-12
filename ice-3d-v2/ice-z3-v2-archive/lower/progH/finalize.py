#!/usr/bin/env python3
"""Turn ./ice solve outputs into exact reduced fractions and safely rounded decimals.
L is rounded DOWN and U rounded UP (15 significant digits), so the decimals stay rigorous."""
import sys, glob
from fractions import Fraction
from decimal import Decimal, getcontext, ROUND_FLOOR, ROUND_CEILING

getcontext().prec = 60


def dec(fr, sig, rounding):
    q = Decimal(fr.numerator) / Decimal(fr.denominator)  # 60-digit precision
    e = q.adjusted()
    return q.quantize(Decimal(1).scaleb(e - sig + 1), rounding=rounding)


rows = []
for fn in sys.argv[1:]:
    d = {}
    for line in open(fn):
        t = line.split()
        for i in range(0, len(t) - 1, 2):
            d[t[i]] = t[i + 1]
    L = Fraction(int(d['L_num']), int(d['L_den']))
    U = Fraction(int(d['U_num']), int(d['U_den']))
    assert L <= U
    name = {'A': 'A', 'a': 'A_untransposed', 'B': 'B', 'T': 'Tper'}[d['type']] + f"({d['P']},{d['Q']})"
    rel = float((U - L) / L)
    rows.append((name, L, U, rel, d))
    print(f"{name}: states 2^{d['n']}, iters {d['iters']}, K {d['K']}, vmin/vmax {d['vmin_over_vmax']}, "
          f"time power {d['time_power']}s exact {d['time_exact']}s")
    print(f"  L = {L.numerator}/{L.denominator}")
    print(f"    = {dec(L, 15, ROUND_FLOOR)}  (rounded down)")
    print(f"  U = {U.numerator}/{U.denominator}")
    print(f"    = {dec(U, 15, ROUND_CEILING)}  (rounded up)")
    print(f"  (U-L)/L = {rel:.3e}")
    print(f"  20 sig. digits: L >= {dec(L, 20, ROUND_FLOOR)}, U <= {dec(U, 20, ROUND_CEILING)}")

print()
print("| matrix | states | L (exact) | U (exact) | L (15 sig, down) | U (15 sig, up) | (U-L)/L |")
print("|---|---|---|---|---|---|---|")
for name, L, U, rel, d in rows:
    print(f"| {name} | 2^{d['n']} | {L.numerator}/{L.denominator} | {U.numerator}/{U.denominator} | "
          f"{dec(L, 15, ROUND_FLOOR)} | {dec(U, 15, ROUND_CEILING)} | {rel:.1e} |")
