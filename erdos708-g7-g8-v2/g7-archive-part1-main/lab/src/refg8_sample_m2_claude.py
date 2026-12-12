#!/usr/bin/env python3
"""refg8_sample_m2_claude.py -- random 8-sets for the referee's spot check of H8(62)
(notes/review-g8-m2-claude.md, task 4).  Output lines "A a1 ... a8" for refg8_hexact_m2_claude.c.

Two families, both with max A = M drawn from [lo, hi]:
  'any'  : uniform 7-subsets of [2, M-1] plus M;
  'hard' : 7-subsets of the composite numbers in (M/11, M) plus a composite M (the only sets that can
           have h = 12, by Lemma EA(a)(b) of the note -- used here only to bias the sample, nothing is
           excluded from the claim).  Within 'hard', half the draws are restricted to 7-smooth elements
           (the slowest, largest-h class seen in the n = 7 pipeline).
usage: python3 refg8_sample_m2_claude.py SEED COUNT FAMILY LO HI
"""
import sys, random


def factor_max(d):
    m, p, big = d, 2, 1
    while p * p <= m:
        while m % p == 0:
            m //= p
            big = p
        p += 1
    return max(big, m) if m > 1 else big


def is_prime(d):
    return d > 1 and factor_max(d) == d


def main():
    seed, count, fam, lo, hi = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3], int(sys.argv[4]), int(sys.argv[5])
    rng = random.Random(seed)
    out = 0
    while out < count:
        M = rng.randint(lo, hi)
        if fam == "any":
            pool = list(range(2, M))
        else:
            if is_prime(M):
                continue
            pool = [d for d in range(2, M) if 11 * d > M and not is_prime(d)]
            if rng.random() < 0.5:
                if factor_max(M) > 7:
                    continue
                pool = [d for d in pool if factor_max(d) <= 7]
        if len(pool) < 7:
            continue
        S = sorted(rng.sample(pool, 7)) + [M]
        print("A " + " ".join(map(str, S)))
        out += 1


if __name__ == "__main__":
    main()
