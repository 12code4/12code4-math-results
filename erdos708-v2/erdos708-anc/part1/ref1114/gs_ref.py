"""Referee (ref1114): gap-smooth sets GS(M; r) straight from the definition.

d in [2, M] is W'-packable at (r, 2) iff d divides q1*q2*p1*p2-type products with at most two
pieces in total, q-pieces sorted decreasingly with q_(i) <= M/(r+i), p-pieces arbitrary primes.
Equivalently (shrinking pieces to divisors) one of:
  (0,1)/(0,2)  Omega(d) <= 2;
  (1,0)        d <= M/(r+1);
  (1,1)        d = q*p, p prime, q <= M/(r+1);
  (2,0)        d = a*b, max(a,b) <= M/(r+1), min(a,b) <= M/(r+2).
GS(M; r) = {d in [2, M] : d not packable}.  All comparisons in exact integers.
Written from the definition only; no imports beyond the standard library.
"""
import sys


def spf_table(N):
    spf = list(range(N + 1))
    i = 2
    while i * i <= N:
        if spf[i] == i:
            for j in range(i * i, N + 1, i):
                if spf[j] == j:
                    spf[j] = i
        i += 1
    return spf


def factor(d, spf):
    f = {}
    while d > 1:
        p = spf[d]
        f[p] = f.get(p, 0) + 1
        d //= p
    return f


def divisors_from(f):
    ds = [1]
    for p, e in f.items():
        ds = [x * p ** k for x in ds for k in range(e + 1)]
    return ds


def packable2(d, M, r, spf):
    f = factor(d, spf)
    if sum(f.values()) <= 2:
        return True
    # cap1: q <= M/(r+1)  <=> q*(r+1) <= M ; cap2: q*(r+2) <= M
    if d * (r + 1) <= M:
        return True
    for p in f:
        if (d // p) * (r + 1) <= M:
            return True
    for a in divisors_from(f):
        b = d // a
        big, small = (a, b) if a >= b else (b, a)
        if big * (r + 1) <= M and small * (r + 2) <= M:
            return True
    return False


def gs(M, r, spf):
    return [d for d in range(2, M + 1) if not packable2(d, M, r, spf)]


if __name__ == "__main__":
    # small hand-checkable examples
    spf = spf_table(100)
    print("GS(20;8) =", gs(20, 8, spf))
    print("GS(16;4) =", gs(16, 4, spf))
    print("GS(27;4) =", gs(27, 4, spf))
