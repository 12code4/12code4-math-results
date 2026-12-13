#!/usr/bin/env python3
"""Independent EXACT certificate for the row LPs of Lemma F.
Own constraint generation (all d, not only maximal), HiGHS solves the LP in floating point, the dual solution
is rounded to rationals and then verified in exact arithmetic (weak duality):
   y >= 0 on the constraint rows, u >= 0 on the bounds z <= 1,  y^T A + u >= c  componentwise,  y^T rhs + sum u <= 2.
The bound multipliers u are DEFINED as the exact deficits max(0, c_j - (y^T A)_j) on the z-columns, so only the
c-columns and the final value need to be checked.  An LP whose rounded dual does not verify is reported (it is then
NOT certified by this script).
Usage: rowlp_exact_own.py LO HI
"""
import sys, itertools
from fractions import Fraction as Fr
import numpy as np
from scipy.optimize import linprog
from common import factor, emin, klog
from rowlp_own import lp_rows

def certify(M, b, f):
    primes = sorted(f); r = len(primes)
    cons = [lp_rows(M, primes, i) for i in range(r)]
    nlp = 0; bad = 0
    for size in range(1, r + 1):
        for Q in itertools.combinations(range(r), size):
            A = []; B = []; owner = []
            for j, qi in enumerate(Q):
                for co, rhs in cons[qi]:
                    A.append(co); B.append(rhs); owner.append(j)
            nq = len(Q)
            Afull = np.array([co + [1.0 if owner[i] == j else 0.0 for j in range(nq)] for i, co in enumerate(A)])
            c = [float(f[p]) for p in primes] + [f[primes[qi]] / emin(M, primes[qi]) for qi in Q]
            res = linprog([-x for x in c], A_ub=Afull, b_ub=np.array(B, dtype=float),
                          bounds=[(0, 1)] * r + [(0, None)] * nq, method='highs')
            nlp += 1
            if res.status != 0: bad += 1; continue
            ok = False
            for den in (60, 2520, 10 ** 6):
                y = [Fr(float(-m)).limit_denominator(den) if -m > 1e-12 else Fr(0) for m in res.ineqlin.marginals]
                # make the c-columns exactly feasible: sum of y over the rows of q must be >= v_q / Emin(q)
                good = True
                for j, qi in enumerate(Q):
                    need = Fr(f[primes[qi]], emin(M, primes[qi]))
                    have = sum(y[i] for i in range(len(y)) if owner[i] == j)
                    if have < need:
                        idx = [i for i in range(len(y)) if owner[i] == j and y[i] > 0]
                        if not idx: good = False; break
                        y[idx[0]] += need - have
                if not good: continue
                val = sum(y[i] * B[i] for i in range(len(y)) if y[i] != 0)
                for col in range(r):
                    s = sum(y[i] * Fr(int(A[i][col])) for i in range(len(y)) if y[i] != 0)
                    cj = Fr(f[primes[col]])
                    if s < cj: val += cj - s            # multiplier u_col of the bound z_col <= 1
                if val <= 2: ok = True; break
            if not ok: bad += 1
    return nlp, bad

def main():
    lo, hi = int(sys.argv[1]), int(sys.argv[2])
    tot_rows = tot_lp = tot_bad = 0; badM = []
    for M in range(lo, hi + 1):
        for b in range(2, M + 1):
            f = factor(b)
            big = [p for p in f if p * p > M]
            if not big:
                if sum(Fr(v, emin(M, p)) for p, v in f.items()) <= 1: continue
            else:
                if sum(Fr(v, emin(M, p)) for p, v in f.items() if p != big[0]) <= Fr(1, 2): continue
            nlp, bad = certify(M, b, f)
            tot_rows += 1; tot_lp += nlp; tot_bad += bad
            if bad: badM.append((M, b))
    print(f"M in [{lo},{hi}]: rows needing LP {tot_rows}, LPs {tot_lp}, LPs NOT certified exactly by a rounded dual: {tot_bad} {badM[:20]}")

if __name__ == '__main__':
    main()
