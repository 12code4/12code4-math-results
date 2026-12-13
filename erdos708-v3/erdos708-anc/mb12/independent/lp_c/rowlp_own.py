#!/usr/bin/env python3
"""Independent re-implementation of the row LP of Lemma F (floating point, HiGHS),
with ALL d <= M/q supported on primes(b) (not only maximal ones), built directly from (D4), (D5).
For each M: every b in [2, M] is either accepted by F1 / F2 (as stated in Part III) or all LPs
(over nonempty Q) must have optimum <= 2.  Reports the largest optimum and the failing b.
Usage: rowlp_own.py M1 M2 ... | rowlp_own.py --range LO HI [STEP]
"""
import sys, itertools
from fractions import Fraction as Fr
import numpy as np
from scipy.optimize import linprog
from common import factor, emin, klog

def smooth(primes, X):
    res = [((0,) * len(primes), 1)]
    for idx, p in enumerate(primes):
        new = []
        for e, d in res:
            ee = list(e); dd = d
            while dd <= X:
                new.append((tuple(ee), dd)); dd *= p; ee[idx] += 1
        res = new
    return res

def lp_rows(M, primes, qi):
    q = primes[qi]; k = klog(M, q); r = len(primes)
    rows = []
    for i0 in range(2, k + 2):                                  # (D4)
        co = [0.0] * r; co[qi] = 1 + sum(range(i0, k + 1))
        rows.append((co, 1 + (k + 1 - i0)))
    for e, d in smooth(primes, M // q):                         # (D5), all d
        for i0 in range(max(2, e[qi] + 2), k + 2):
            co = [float(x) for x in e]; co[qi] += 1 + sum(range(i0, k + 1))
            rows.append((co, 2 + (k + 1 - i0)))
    return rows

def check_b(M, b, f):
    primes = sorted(f); r = len(primes)
    cons = [lp_rows(M, primes, i) for i in range(r)]
    worst = -1.0
    for size in range(1, r + 1):
        for Q in itertools.combinations(range(r), size):
            nv = r + len(Q)
            A = []; B = []
            for j, qi in enumerate(Q):
                for co, rhs in cons[qi]:
                    row = co + [0.0] * len(Q); row[r + j] = 1.0
                    A.append(row); B.append(rhs)
            c = [-float(f[p]) for p in primes] + [-f[primes[qi]] / emin(M, primes[qi]) for qi in Q]
            res = linprog(c, A_ub=np.array(A), b_ub=np.array(B, dtype=float),
                          bounds=[(0, 1)] * r + [(0, None)] * len(Q), method='highs')
            if res.status != 0: return None
            worst = max(worst, -res.fun)
    return worst

def check_M(M):
    n1 = n2 = n3 = 0; worst = (-1.0, None); fails = []
    for b in range(2, M + 1):
        f = factor(b)
        big = [p for p in f if p * p > M]
        if not big:
            if sum(Fr(v, emin(M, p)) for p, v in f.items()) <= 1: n1 += 1; continue
        else:
            fd = {p: v for p, v in f.items() if p != big[0]}
            if sum(Fr(v, emin(M, p)) for p, v in fd.items()) <= Fr(1, 2): n2 += 1; continue
        w = check_b(M, b, f); n3 += 1
        if w is None or w > 2 + 1e-7: fails.append((b, w))
        if w is not None and w > worst[0]: worst = (w, b)
    return n1, n2, n3, worst, fails

if __name__ == '__main__':
    if sys.argv[1] == '--range':
        lo, hi = int(sys.argv[2]), int(sys.argv[3]); st = int(sys.argv[4]) if len(sys.argv) > 4 else 1
        Ms = range(lo, hi + 1, st)
    else:
        Ms = [int(a) for a in sys.argv[1:]]
    failM = []; gw = (-1.0, None, None); tot = [0, 0, 0]
    for M in Ms:
        n1, n2, n3, worst, fails = check_M(M)
        tot[0] += n1; tot[1] += n2; tot[2] += n3
        if fails: failM.append(M)
        if worst[0] > gw[0]: gw = (worst[0], M, worst[1])
        if len(Ms) <= 12: print(f"M={M}: F1 {n1}, F2 {n2}, LP rows {n3}, largest LP optimum {worst}, fails {fails[:6]}")
    print(f"M list of {len(Ms)} values ({Ms[0]}..{Ms[-1]}): F1 {tot[0]}, F2 {tot[1]}, LP rows {tot[2]}; largest LP optimum overall {gw}; failing M: {failM}")
