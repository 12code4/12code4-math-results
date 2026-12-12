#!/usr/bin/env python3
"""Referee 4.6.12 W = 35 (machine 3, 2026-11-28): where does the naive step's thin uniform-delta reserve come from?
Applies the lab's uniform relative perturbation (lo(1-delta), hi(1+delta)) only to one group of keys (W range, or the
top LOW lines) and reports, per group and method, the largest delta for which rho(M) >= 1 still holds (vector-free,
leading minors; final_check.py's arithmetic).  Also prints each group's own largest relative bracket width.
Usage: python3 reserve_split.py CERT"""
import sys
import final_check as fc

P = fc.parse(sys.argv[1], 200)
Wmax = P['Wmax']
groups = [('W<=10', lambda k: k[1] <= 10), ('11<=W<=21', lambda k: 11 <= k[1] <= 21),
          ('22<=W<=30', lambda k: 22 <= k[1] <= 30), ('31<=W<=34', lambda k: 31 <= k[1] <= 34),
          ('top LOW W=35', lambda k: k[1] == Wmax)]


def run(meth, sel, d):
    Q = dict(P)
    lo, hi = dict(P['lo']), dict(P['hi'])
    for k in lo:
        if sel(k):
            lo[k] = lo[k] - lo[k] * d
            if k in hi:
                hi[k] = hi[k] + hi[k] * d
    Q['lo'], Q['hi'] = lo, hi
    return fc.evaluate(Q, meth)[0]


for name, sel in groups:
    ws = [float(P['hi'][k] - P['lo'][k]) / float(P['hi'][k]) for k in P['hi'] if sel(k) and P['hi'][k].m > 0]
    out = [f'{name:13s} max width {max(ws) if ws else 0:.2e}']
    for meth in ('naive', 'center'):
        r = fc.bisect(lambda t: run(meth, sel, fc.dy_of_float(t)), 1e-16, 1e-15, 12)
        out.append(f'{meth}: delta* = {r:.3e}')
    print('  '.join(out), flush=True)
