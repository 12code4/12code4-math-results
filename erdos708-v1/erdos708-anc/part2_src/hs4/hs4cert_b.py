"""Checker B for Lemma HS4G, independent of hs4cert.py: Fractions, trial-division
primality, divisors by a sqrt loop, small values enumerated as v with v > tau (Fraction).
Usage: python3 hs4cert_b.py c n_lo n_hi   -> prints PASS/FAIL per n and summary.
"""
import sys
from fractions import Fraction


def is_prime(p):
    if p < 2:
        return False
    d = 2
    while d * d <= p:
        if p % d == 0:
            return False
        d += 1
    return True


def divs(x):
    out = []
    d = 1
    while d * d <= x:
        if x % d == 0:
            out.append(d)
            out.append(x // d)
        d += 1
    return out


def gstar_b(x, n, M):
    lam = Fraction((2 * n - 1) * x, M)
    tau = Fraction(M, 2 * n)
    if x > M:
        return False
    ds = divs(x)
    if any(is_prime(d) and not d < lam for d in ds):
        return False
    if any(lam <= d <= tau for d in ds):
        return False
    return True


def ok(n, c):
    M = c * n * n
    M = M.numerator // M.denominator + (1 if M.denominator != 1 else 0)
    tau = Fraction(M, 2 * n)
    if 4 * n - 2 > M:
        return M, False
    v = int(tau) + 1 if tau.denominator != 1 else int(tau) + 1
    while v < 2 * n:
        assert v > tau
        if gstar_b(v, n, M) or gstar_b(2 * v, n, M):
            return M, False
        v += 1
    return M, True


if __name__ == "__main__":
    c = Fraction(sys.argv[1])
    lo, hi = int(sys.argv[2]), int(sys.argv[3])
    fails = []
    for n in range(lo, hi + 1):
        M, r = ok(n, c)
        if not r:
            fails.append(n)
        print(n, M, "PASS" if r else "FAIL")
    print("SUMMARY c=%s [%d,%d] fails=%d last_fail=%s" % (c, lo, hi, len(fails), fails[-1] if fails else None))
