"""Referee scratch helpers (own code)."""
from fractions import Fraction as Fr
from math import isqrt


def primes_upto(n):
    if n < 2:
        return []
    s = bytearray([1]) * (n + 1)
    s[0] = s[1] = 0
    for i in range(2, isqrt(n) + 1):
        if s[i]:
            s[i * i::i] = bytearray(len(range(i * i, n + 1, i)))
    return [i for i in range(n + 1) if s[i]]


def vp(x, p):
    v = 0
    while x % p == 0:
        x //= p
        v += 1
    return v


def factor(n):
    f = {}
    p = 2
    while p * p <= n:
        while n % p == 0:
            f[p] = f.get(p, 0) + 1
            n //= p
        p += 1
    if n > 1:
        f[n] = f.get(n, 0) + 1
    return f


def emin(M, p):
    # floor(sqrt(M)/p) + 1 ; for p > sqrt(M) this is 1
    return isqrt(M) // p + 1


def klog(M, p):
    k = 0
    q = p
    while q <= M:
        k += 1
        q *= p
    return k


def pos(t):
    return t if t > 0 else t * 0


def f1(t):  # (t-1)_+
    return t - 1 if t > 1 else Fr(0)


def g0(t):
    u = f1(t)
    return u if u < 1 else Fr(1)
