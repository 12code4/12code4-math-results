"""Float Newton step for the multi-class bridge criterion from DB lines (Claude, machine 3, 2026-11-26).

Reads the XC line and the float 'DB i W j B dB/dx' lines (bridges_per.c --cert --dbtoo, or --dual) of one or
several per-start-class outputs at the SAME x, forms rho(sum_{W<=Wmax} A_W(x)) and d rho/dx with
bridges_per_post.dual_root (float, no rigour) and prints the Newton point x1 = x - (rho-1)/rho' and
x1*(1+eps) as a hex double, the candidate x_c of the next certified run.  Not part of any certificate.
Usage: python3 newton.py [--eps 1e-9] [--wmax W] FILE [FILE ...]
"""
import argparse
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from bridges_per_post import dual_root  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument('files', nargs='+')
ap.add_argument('--eps', type=float, default=1e-9)
ap.add_argument('--wmax', type=int, default=None)
a = ap.parse_args()
db, x = {}, None
for fn in a.files:
    for line in open(fn, encoding='utf-8', errors='replace'):
        t = line.split()
        if not t:
            continue
        if t[0] == 'XC':
            xf = float.fromhex(t[1])
            assert x is None or x == xf, 'files at different x'
            x = xf
        elif t[0] == 'DB':
            k = (int(t[1]), int(t[2]), int(t[3]))
            db[k] = (float(t[4]), float(t[5]))
if x is None:   # --dual output: x on the RHO line
    for fn in a.files:
        for line in open(fn):
            if line.startswith('RHO x='):
                x = float(line.split()[1][2:])
Wmax = a.wmax or max(W for (_, W, _) in db)
lam, d = dual_root(db, None, Wmax)
x1 = x - (lam - 1) / d
xc = x1 * (1 + a.eps)
print(f"x={x!r} Wmax={Wmax} rho={lam:.15f} drho={d:.10g} (x/rho) drho/dx={x*d/lam:.6f}")
print(f"newton x1={x1!r} 1/x1={1/x1:.12f}  rel step={(x1-x)/x:.3e}")
print(f"XC_NEXT {xc.hex()} {xc!r} 1/x={1/xc:.12f} (eps={a.eps:g})")
