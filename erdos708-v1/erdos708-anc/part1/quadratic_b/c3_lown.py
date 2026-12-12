"""Computer-assisted extension of Lemma C3 (note quadratic-b-claude-2026-12-04.md, Section 5)
below n = 81.  For each n in [NLO, NHI]:
 (a) find the least integer R0 >= n such that, at M0 = R0^2, the four analytic lower bounds
     of Lemma C3 (cases 2a, 2b, and for every prime 3 <= p < n the better of II and I),
     each nondecreasing in R = sqrt(M), are >= 0.  Checked in exact rationals with a
     rational upper bound eps_hi >= sqrt(n)/R0 and rational bounds for sqrt(3).
     By monotonicity this covers every M >= R0^2.
 (b) for every M in [n^2, R0^2 - 1], check the per-modulus condition Q_d exactly
     (c3cond.worst with gamma 'exact', delta = 0): slack >= 0 for every admissible d.
Prints per n: R0, number of M checked, least exact slack, and PASS/FAIL.
Usage: python3 c3_lown.py NLO NHI
"""
import sys
from fractions import Fraction as F
from math import isqrt
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from c3cond import spf_table, worst

S3LO, S3HI = F(57735, 100000), F(577351, 1000000)      # 1/sqrt3
H2LO = F(866025, 1000000)                              # sqrt3/2 >= this
assert (S3LO ** 2) * 3 < 1 < (S3HI ** 2) * 3 and (H2LO * 2) ** 2 < 3

def sqrt_hi(n, D=10 ** 6):
    return F(isqrt(n * D * D) + 1, D)

def isprime(p):
    return p > 1 and all(p % k for k in range(2, isqrt(p) + 1))

def analytic_ok(n, R):
    """all four bounds >= 0 at M = R^2 (R integer >= n); exact rationals."""
    e = sqrt_hi(n) / R                  # >= eps0 = sqrt(n)/R
    if e > F(1, 2):
        return False
    # 2a: theta = 1/2 + 3/2 e ;  R*(1/sqrt3 - theta*(1/sqrt3 + 1 - sqrt3/2)) - 1 >= 0
    th = F(1, 2) + F(3, 2) * e
    if not (F(2, 5) <= th < 1): return False   # domain of the 2a monotonicity argument
    if R * (S3LO - th * (S3HI + 1 - H2LO)) - 1 < 0: return False
    # 2b: theta = 1/3 + 4/3 e in [1/3, (3+sqrt3)/6): 2 R^2 th(1-th) >= (1 + th R)^2
    th = F(1, 3) + F(4, 3) * e
    if not (6 * th * th - 6 * th + 1 < 0): return False
    if 2 * R * R * th * (1 - th) < (1 + th * R) ** 2: return False
    for p in range(3, n):
        if not isprime(p): continue
        th = F(1, p) + (1 + F(1, p)) * e
        okII = th < F(3, 4) and th >= F(1, p) and 4 * R * R * th * (1 - th) >= p * (1 + th * R) ** 2
        okI = p - th * n - 1 >= 0
        if not (okII or okI): return False
    return True

if __name__ == '__main__':
    lo, hi = int(sys.argv[1]), int(sys.argv[2])
    allpass = []
    for n in range(lo, hi + 1):
        R0 = n
        while not analytic_ok(n, R0):
            R0 += 1
        spf = spf_table(max(R0 * R0, 4 * n) + 1)
        least = None; where = None
        for M in range(n * n, R0 * R0):
            w = worst(n, M, 0, 'exact', spf)
            if w is None: continue
            if least is None or w[0] < least:
                least, where = w[0], (M,) + tuple(w[1:5])
        ok = least is None or least >= 0
        if ok: allpass.append(n)
        print(n, 'R0', R0, 'M checked', R0 * R0 - n * n,
              'least slack', None if least is None else float(least), where, 'PASS' if ok else 'FAIL')
    # least n1 such that every n in [n1, hi] passes
    n1 = hi + 1
    while n1 - 1 >= lo and (n1 - 1) in allpass: n1 -= 1
    print('all n in [%d, %d] pass' % (n1, hi))
