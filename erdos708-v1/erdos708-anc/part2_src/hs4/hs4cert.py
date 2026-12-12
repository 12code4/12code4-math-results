"""Checker A for Lemma HS4G (Hall for small values alone, |V_min| = 4, D_A <= 1).

Condition (per n, at M0 = ceil(c n^2)):  for every integer v with M0 < 2n v and v <= 2n-1,
   v not in G*(M0)  and  2v not in G*(M0),   and  4n-2 <= M0,
where G*(M) = {x <= M : every prime p | x has p*M < (2n-1)x, and no divisor u of x has
              u*M >= (2n-1)x and 2n*u <= M}  (Lemma GS form; GS(M;2n-2) is a subset).
Exact integers only.  Usage: python3 hs4cert.py c_num/c_den n_lo n_hi
Prints every failing n (with the offending x) and the closed-form tail start
(Lemma C + Lemma E: M^3 >= 4n(2n-1)^4 for all n >= ceil(64/c^3)).
"""
import sys
from fractions import Fraction
from math import isqrt


def spf_table(N):
    s = list(range(N + 1))
    for i in range(2, isqrt(N) + 1):
        if s[i] == i:
            for j in range(i * i, N + 1, i):
                if s[j] == j:
                    s[j] = i
    return s


def factor(x, spf):
    f = {}
    while x > 1:
        p = spf[x]
        f[p] = f.get(p, 0) + 1
        x //= p
    return f


def divisors(f):
    ds = [1]
    for p, k in f.items():
        ds = [d * p ** j for d in ds for j in range(k + 1)]
    return ds


def in_gstar(x, n, M, spf):
    if x > M:
        return False
    f = factor(x, spf)
    for p in f:
        if p * M >= (2 * n - 1) * x:
            return False
    for u in divisors(f):
        if u * M >= (2 * n - 1) * x and 2 * n * u <= M:
            return False
    return True


def check_n(n, c, spf):
    M = -((-c.numerator * n * n) // c.denominator)  # ceil(c n^2)
    bad = []
    if 4 * n - 2 > M:
        bad.append(("4n-2>M", None))
    vlo = M // (2 * n) + 1          # least v with 2n v > M
    for v in range(vlo, 2 * n):
        if in_gstar(v, n, M, spf):
            bad.append(("v", v))
        if in_gstar(2 * v, n, M, spf):
            bad.append(("2v", v))
    return M, bad


def closed_form_ok(n, M):
    # Lemma C (v <= a*) and Lemma E (2v <= sqrt2 a*), tau >= 8
    return M ** 3 >= 4 * n * (2 * n - 1) ** 4 and M >= 16 * n


if __name__ == "__main__":
    c = Fraction(sys.argv[1])
    lo, hi = int(sys.argv[2]), int(sys.argv[3])
    spf = spf_table(4 * hi + 10)
    fails = []
    cf_fail_last = None
    for n in range(lo, hi + 1):
        M, bad = check_n(n, c, spf)
        if bad:
            fails.append(n)
            print("FAIL n=%d M0=%d %s" % (n, M, bad[:6]))
        if not closed_form_ok(n, M):
            cf_fail_last = n
    tail = -((-64 * c.denominator ** 3) // c.numerator ** 3)  # ceil(64/c^3)
    print("c=%s range [%d,%d]: failing n: %d, last failing n: %s" % (c, lo, hi, len(fails), fails[-1] if fails else None))
    print("closed form (M^3>=4n(2n-1)^4, M>=16n) last failing n in range: %s; c^3 n >= 64 for n >= %d" % (cf_fail_last, tail))
