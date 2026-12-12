"""Exact check of bridges_per --beamval output (Claude, 2026-11-26).

For every BEAMLOW i W j K Plo line: the beamed FE_DOWNWARD value must be <= the certified upper end
Phi + chi*theta/(1-theta) of the CERT line (i, W, j) of the same file (exact rationals, fractions.Fraction).
Reports the relative deficit 1 - beam/Plo_exact (Plo_exact = the certified lower end) per (W, K) and the
largest K = 0 excess over Plo (an unpruned beam may run more rows than the certified pass).
Usage: python3 beamval_check.py FILE [FILE ...]      exit 1 on any violation.
"""
import sys
from collections import defaultdict
from fractions import Fraction as F


def hexf(s):
    return F(float.fromhex(s))


def main():
    viol = n = 0
    rows = defaultdict(list)
    for fn in sys.argv[1:]:
        cert, xc = {}, None
        for line in open(fn):
            t = line.split()
            if not t:
                continue
            if t[0] == 'XC':
                assert xc is None or xc == t[1], 'files at different x'
                xc = t[1]
            elif t[0] == 'CERT':
                cert[(int(t[1]), int(t[2]), int(t[3]))] = tuple(hexf(z) for z in t[4:8])
            elif t[0] == 'BEAMLOW':
                i, W, j, K = (int(z) for z in t[1:5])
                b = hexf(t[5])
                Plo, Phi, chi, th = cert[(i, W, j)]
                assert 0 <= th < 1
                hi = Phi + chi * th / (1 - th)
                n += 1
                ok = 0 <= b <= hi
                viol += not ok
                rows[(W, K)].append((i, j, float(1 - b / Plo), ok))
                if not ok:
                    print('VIOLATION', fn, line.strip(), 'hi =', float(hi))
    print(f'{n} BEAMLOW lines checked against the certified upper ends: {viol} violations')
    print(' W      K   lines  max rel deficit  min rel deficit (negative: beam above the certified lower end)')
    for (W, K) in sorted(rows):
        d = [r[2] for r in rows[(W, K)]]
        print(f'{W:2d} {K:9d} {len(d):5d}   {max(d):+.3e}      {min(d):+.3e}')
    sys.exit(1 if viol else 0)


if __name__ == '__main__':
    main()
