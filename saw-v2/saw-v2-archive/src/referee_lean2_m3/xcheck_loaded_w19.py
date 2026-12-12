#!/usr/bin/env python3
"""Referee round 2 (machine 3, 2026-11-27): numerical cross-check of the span-19 tables that --lean2load read into the
W = 20 runs of 3.3.4.3.4 (classes 0, 1).  The W = 20 runs give, from the LOADED tables, two-sided brackets and float
B, dB/dx at two points x_a < x_b (rounds 2 and 1).  The W = 19 runs give, from tables BUILT by lean_build (round 1)
or loaded by --leanload (round 2), lower values (LOW lines) at two other points x_c < x_d.  A cubic Hermite
interpolant through (x_a, B, B'), (x_b, B, B') extrapolated to x_c, x_d must match the LOW values to the
extrapolation error (a few 1e-7 relative here); a table from another lattice, class or span would miss by O(1).
[numerical consistency check, not a proof]  Usage: xcheck_loaded_w19.py RESULTS_DIR
"""
import sys
R = sys.argv[1]


def read(fn):
    xc, d = None, {}
    for line in open(fn):
        t = line.split()
        if not t: continue
        if t[0] == 'XC': xc = float.fromhex(t[1])
        if t[0] in ('CERT', 'LOW', 'DB') and t[2] == '19':
            k = (int(t[1]), int(t[3]))
            v = float.fromhex(t[4]) if t[0] != 'DB' else (float(t[4]), float(t[5]))
            d.setdefault(t[0], {})[k] = v
    return xc, d


worst = 0
for i in (0, 1):
    xa, A = read(f'{R}/3-3-4-3-4_W20_p2_start{i}.txt'); xb, B = read(f'{R}/3-3-4-3-4_W20_p1_start{i}.txt')
    xc, C = read(f'{R}/3-3-4-3-4_W19_p2_start{i}.txt'); xd, D = read(f'{R}/3-3-4-3-4_W19_p1_start{i}.txt')
    for j in (2, 3):
        fa, da = A['DB'][(i, j)]; fb, db = B['DB'][(i, j)]
        h = xb - xa
        def herm(x):
            t = (x - xa) / h
            h00, h10, h01, h11 = 2*t**3 - 3*t**2 + 1, t**3 - 2*t**2 + t, -2*t**3 + 3*t**2, t**3 - t**2
            return h00 * fa + h10 * h * da + h01 * fb + h11 * h * db
        for x, low, lab in ((xc, C['LOW'][(i, j)], 'W19 r2 (leanload)'), (xd, D['LOW'][(i, j)], 'W19 r1 (built)')):
            rel = herm(x) / low - 1; worst = max(worst, abs(rel))
            print(f'i={i} j={j} {lab}: x={x!r} LOW={low:.15f} Hermite from loaded-table DB at W20 = {herm(x):.15f} rel diff {rel:+.2e}')
        # the two-sided brackets of the loaded tables contain the float DB values
        for lab, E in (('W20 r2', A), ('W20 r1', B)):
            assert E['CERT'][(i, j)] <= E['DB'][(i, j)][0] * (1 + 1e-12), lab
print(f'worst relative difference {worst:.2e}')
