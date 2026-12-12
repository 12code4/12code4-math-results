#!/usr/bin/env python3
"""Heuristic float cross-check of P_d (no two-value reduction): maximise Psi_d(t) over [0,1)^d directly
by multistart coordinate ascent (golden-section in each coordinate), and compare with P_d / 2^40.
usage: psi_direct.py lam q Pfile [starts]
Expected: max found <= P_d/2^40 and close to it (relative gap ~1e-6). [heuristic]"""
import sys, math, random
from fractions import Fraction

lam = float(Fraction(sys.argv[1])); q = float(Fraction(sys.argv[2]))
a = q / (q - 1); p = a / 2
P = {}
for line in open(sys.argv[3]):
    if line.startswith('#') or not line.strip():
        continue
    d, v = line.split(); P[int(d)] = int(v)
starts = int(sys.argv[4]) if len(sys.argv) > 4 else 30


def psi(t):
    F = lam
    for ti in t:
        F *= (1 - ti)
    s = sum(ti ** p for ti in t)
    if s <= 0 or F <= 0:
        return 0.0
    return (F / (1 + F)) ** (q / 2) * s ** (q - 1)


def golden(f, lo, hi, it=60):
    g = (math.sqrt(5) - 1) / 2
    x1 = hi - g * (hi - lo); x2 = lo + g * (hi - lo); f1 = f(x1); f2 = f(x2)
    for _ in range(it):
        if f1 < f2:
            lo, x1, f1 = x1, x2, f2; x2 = lo + g * (hi - lo); f2 = f(x2)
        else:
            hi, x2, f2 = x2, x1, f1; x1 = hi - g * (hi - lo); f1 = f(x1)
    return (x1, f1) if f1 > f2 else (x2, f2)


rnd = random.Random(1)
for d in sorted(P):
    best = 0.0
    for st in range(starts):
        t = [rnd.random() * 0.4 for _ in range(d)]
        if st == 0:
            t = [0.1] * d
        cur = psi(t)
        for sweep in range(40):
            for i in range(d):
                def f(x):
                    tt = t[:]; tt[i] = x; return psi(tt)
                x, v = golden(f, 0.0, 0.999999)
                if v >= cur:
                    t[i] = x; cur = v
        best = max(best, cur)
    bound = P[d] / 2 ** 40
    print(f"d={d}: direct max {best:.12f}  P_d/2^40 {bound:.12f}  rel gap {bound/best-1:.2e}  {'OK' if best <= bound else 'EXCEEDS BOUND'}", flush=True)
