#!/usr/bin/env python3
"""Own check of the elementary small-M criterion (2n sites, no LP):

Rows a with omega(a) <= 2 are split into their (at most two) full prime powers, all
deferred.  A row a with omega(a) >= 3 defers its largest full prime power Q(a) and
needs one site of the window divisible by d(a) = a / Q(a), distinct sites for distinct
rows.  Deferred full prime powers cost at most one site each (level-domination lemma),
so h(A, I) <= 2n as soon as the family {multiples of d(a) in I : a in A, omega(a) >= 3}
has a system of distinct representatives for EVERY A in [2, M] and EVERY window I of
length M.  Sufficient (uniform in A and I): for every y >= 1,

      N_M(y) := #{ a <= M : omega(a) >= 3, d(a) >= y }  <=  floor(M / y),

because a subfamily whose smallest d equals y has union of size >= floor(M/y) (the
multiples of that y) and at most N_M(y) members.  This script reports the M for which
the criterion holds.  Usage: small_m_sdr.py [MMAX=400]
"""
import sys

def factor(n):
    f = {}; p = 2
    while p * p <= n:
        while n % p == 0:
            f[p] = f.get(p, 0) + 1; n //= p
        p += 1
    if n > 1: f[n] = f.get(n, 0) + 1
    return f

def main():
    MMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 400
    d_of = {}
    for a in range(2, MMAX + 1):
        f = factor(a)
        if len(f) >= 3:
            Q = max(p ** e for p, e in f.items())
            d_of[a] = a // Q
    ok = []; bad = []
    for M in range(2, MMAX + 1):
        ds = sorted(d for a, d in d_of.items() if a <= M)
        good = True; witness = None
        for y in sorted(set(ds)):
            cnt = sum(1 for d in ds if d >= y)
            if cnt > M // y:
                good = False; witness = (y, cnt, M // y); break
        (ok if good else bad).append(M)
        if not good and len(bad) <= 3:
            print(f"M = {M}: criterion fails at y = {witness[0]}: N = {witness[1]} > floor(M/y) = {witness[2]}")
    first_bad = bad[0] if bad else None
    print(f"criterion holds for every M in [2, {first_bad - 1 if first_bad else MMAX}]")
    print(f"number of M <= {MMAX} where it fails: {len(bad)}; where it holds: {len(ok)}")
    print("M >= first failure where it still holds:", [M for M in ok if first_bad and M > first_bad][:40])

if __name__ == '__main__':
    main()
