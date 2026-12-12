"""Brute-force Fraction reference for dbound(M,k) (test of loc3_second.c only).
Literal Lemma CB formulas with Fractions; optimal partition by plain O(L^2) DP with full capacity
recomputation (no monotonicity shortcuts).  usage: python3 loc3_pyref.py cn cd n  (reads C test lines on stdin)
"""
import sys
from fractions import Fraction as F
from functools import lru_cache

def main():
    cn, cd, n = map(int, sys.argv[1:4])
    M = -(-cn * n * n // cd)
    def capf(x, X, l):
        t = -(-M // X) - 1
        if t < 1:
            return X - x
        h = F(X - x - 1, x + 1)
        for K in range(2, X - x + 1):
            q = K * K // 4
            CS = F(K * K * t * t) / (K * t + K * (K - 1) + 2 * t * q * h)
            BF = K * t - F(K * (K - 1), 2) - t * q * h
            if CS >= l or BF >= l:
                return K - 1
        return X - x
    def best(a, b, l):
        if b <= a:
            return 0
        f = {a: 0}
        for X in range(a + 1, b + 1):
            f[X] = min(capf(x, X, l) + f[x] for x in range(a, X))
        return f[b]
    bad = 0; cnt = 0
    for line in sys.stdin:
        nn, k, g, e = map(int, line.split())
        a = 2 * M // (k + 2); l = k - 1
        b2 = -(-(k + 2) // 2) - 1
        N1 = best(a, k - 1, l); N2 = best(a, b2, l)
        d = 1 + N1 + N2 * (N2 + 1) // 2
        cnt += 1
        if d != e or g < e:
            bad += 1
            print("MISMATCH", nn, k, g, e, d)
    print(f"n={n} M={M} lines={cnt} mismatches={bad}")

main()
