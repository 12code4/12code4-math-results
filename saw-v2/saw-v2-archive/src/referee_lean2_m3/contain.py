#!/usr/bin/env python3
"""Referee (machine 3, 2026-11-27): do the two-sided --lean2 CERT brackets contain the brute-force value?

Inputs: a bridges_per output (CERT lines at some x) and brute.c outputs (BR, CN, KT lines, NMAX = N, R > 0).
For every (i, W, j) with W <= the brute range, in exact rationals:
   S_N  = sum_{n <= N} b_n x^n                      (a lower bound of B_W^{ij}(x))
   T    = c_N x^N (G - 1),  G = (sum_{s<R} K_s x^s) / (1 - K_R x^R)  if K_R x^R < 1
          (c_{N+t}(v) <= c_N(v) K_t and K_{qR+s} <= K_R^q K_s by submultiplicativity: a rigorous bound on the tail)
   checks:  S_N <= Phi + chi theta/(1-theta)   (the upper end of the bracket is an upper bound)
            Plo <= S_N + T                      (only when T is finite: the lower end is a lower bound)
   and that the set of nonzero keys agrees.  Reports the relative width T/S_N of the brute-force interval next to
   the relative width of the CERT bracket, so one can see when the second test has teeth.
Usage: contain.py CERTOUT BRUTE1 [BRUTE2 ...]
"""
import sys
from fractions import Fraction


def hexf(s):
    return Fraction(float.fromhex(s))


cert, X = {}, None
for line in open(sys.argv[1]):
    t = line.split()
    if t and t[0] == 'XC':
        X = hexf(t[1])
    if t and t[0] == 'CERT':
        cert[(int(t[1]), int(t[2]), int(t[3]))] = tuple(hexf(z) for z in t[4:8])
br, cn, kt = {}, {}, {}
for f in sys.argv[2:]:
    for line in open(f):
        t = line.split('#')[0].split()
        if not t:
            continue
        if t[0] == 'BR':
            br[(int(t[1]), int(t[2]), int(t[3]))] = [int(z) for z in t[4:]]
        elif t[0] == 'CN':
            cn[(int(t[1]), int(t[2]))] = [int(z) for z in t[3:]]
        elif t[0] == 'KT':
            kt[(int(t[1]), int(t[2]))] = [int(z) for z in t[3:]]
Ws = {(i, W) for (i, W) in cn}
nk = bad = tight = 0
worst_up, worst_lo = None, None
for (i, W, j) in sorted(set(br) | {k for k in cert if (k[0], k[1]) in Ws}):
    if (i, W) not in Ws:
        continue
    nk += 1
    if (i, W, j) not in cert or (i, W, j) not in br:
        print('KEY MISMATCH', (i, W, j), (i, W, j) in cert, (i, W, j) in br); bad += 1; continue
    b = br[(i, W, j)]; N = len(b) - 1
    S = sum(Fraction(bn) * X ** n for n, bn in enumerate(b))
    Plo, Phi, chi, th = cert[(i, W, j)]
    hi = Phi + chi * th / (1 - th)
    ok_up = S <= hi
    K = kt.get((i, W)); T = None
    if K:
        R = len(K) - 1
        if K[R] * X ** R < 1:
            G = sum(Fraction(K[s]) * X ** s for s in range(R)) / (1 - K[R] * X ** R)
            T = cn[(i, W)][N] * X ** N * (G - 1)
    ok_lo = T is None or Plo <= S + T
    if not (ok_up and ok_lo):
        bad += 1
        print('FAIL', (i, W, j), 'S<=hi', ok_up, 'Plo<=S+T', ok_lo)
    wb = float((hi - Plo) / hi)
    wt = float(T / S) if T is not None and S > 0 else None
    if wt is not None and wt < wb:
        tight += 1
    print(f'{i} {W} {j}: S_N={float(S):.15e} brute rel width={wt if wt is None else f"{wt:.2e}"} cert rel width={wb:.2e} '
          f'(hi-S)/hi={float((hi - S) / hi):.2e} ok={ok_up and ok_lo}')
print(f'SUMMARY x={float(X)!r}: {nk} keys, {bad} failures; two-sided test has teeth (brute width < bracket width) on {tight} keys')
