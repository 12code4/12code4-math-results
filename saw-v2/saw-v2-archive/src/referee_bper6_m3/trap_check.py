"""Two-point consistency of a certificate's values across its two rounds (referee, 2026-11-27).  Float, no rigour.

Round 1 built the top-span lean tables (and saved them); round 2 loaded them at another x.  For every key, with
values b1, b2 (LOW, or the CERT midpoint) and float derivatives d1, d2 (DB lines) at x1, x2, the trapezoid rule
gives b2 - b1 = (x2 - x1)(d1 + d2)/2 + O(|x2 - x1|^3 b'''), so the relative defect
  e = |b2 - b1 - (x2 - x1)(d1 + d2)/2| / b2
is small (about (n |dx|/x)^3 / 12 for walks of typical length n) when both rounds evaluate the same series, and
O(1) when a loaded table differs from the built one.  Prints the largest e over top-span keys and over lower keys.
Usage: python3 trap_check.py ROUND1_START_FILES -- ROUND2_START_FILES
"""
import sys


def load(files):
    x, val, der = None, {}, {}
    for fn in files:
        for line in open(fn):
            t = line.split()
            if not t:
                continue
            if t[0] == 'XC':
                x = float.fromhex(t[1])
            elif t[0] == 'CERT':
                val[(int(t[1]), int(t[2]), int(t[3]))] = (float.fromhex(t[4]) + float.fromhex(t[5])) / 2
            elif t[0] == 'LOW':
                val[(int(t[1]), int(t[2]), int(t[3]))] = float.fromhex(t[4])
            elif t[0] == 'DB':
                der[(int(t[1]), int(t[2]), int(t[3]))] = float(t[5])
    return x, val, der


k = sys.argv.index('--')
x1, v1, d1 = load(sys.argv[1:k])
x2, v2, d2 = load(sys.argv[k + 1:])
Wmax = max(W for (_, W, _) in v2)
top, low, worst = 0.0, 0.0, None
for key in v2:
    if key not in v1 or key not in d1 or key not in d2 or v2[key] == 0:
        continue
    e = abs(v2[key] - v1[key] - (x2 - x1) * (d1[key] + d2[key]) / 2) / v2[key]
    if key[1] == Wmax:
        if e > top:
            top, worst = e, key
    else:
        low = max(low, e)
print(f'x1={x1!r} x2={x2!r} rel dx={(x2 - x1) / x1:.3e}; {len(v2)} keys; max trapezoid defect: top span (W={Wmax}) '
      f'{top:.2e} (key {worst}), lower spans {low:.2e}')
