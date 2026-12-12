#!/usr/bin/env python3
"""refg8_gs_m2_claude.py -- independent referee enumeration of GS(M; r) and of the
Lemma GX family {A : |A| = n, max A = M, A subset GS(M; r)}
(referee of notes/g8-scout-m2-claude.md; see notes/review-g8-m2-claude.md).

Written from the definition only (Entry 0; n6-rows-opus.md Lemma W'; entry-draft-g7.md Lemma GS).
It imports nothing from the g7f / g8 code.

d in [2, M] is W'-packable at (r, 2) iff d divides a product of at most 2 pieces, a capped piece
being an integer q with q_(i) <= M/(r+i) (i-th capped piece, in some order), an uncapped piece a prime.
Dividing out (d | q1 q2 => d = x y with x | q1, y | q2), this holds iff d = x*y (x, y >= 1) with one of
   (i)   x, y each in {1} u Primes                      (uncapped or empty pieces)
   (ii)  x in {1} u Primes and (r+1)*y <= M             (one uncapped piece, one capped piece <= M/(r+1))
   (iii) (r+1)*x <= M and (r+2)*y <= M                  (two capped pieces)
GS(M; r) = {d in [2, M] : d not packable}.

Usage: python3 refg8_gs_m2_claude.py [r] [n]     (defaults r = 9, n = 8)
Prints a per-M summary (lines starting with '#') and one line "A a1 ... an" per set (max last).
"""
import sys
from itertools import combinations


def is_prime(n):
    if n < 2:
        return False
    i = 2
    while i * i <= n:
        if n % i == 0:
            return False
        i += 1
    return True


def packable(d, M, r):
    for x in range(1, d + 1):
        if d % x:
            continue
        y = d // x
        xu = (x == 1) or is_prime(x)
        yu = (y == 1) or is_prime(y)
        if xu and yu:
            return True
        if xu and (r + 1) * y <= M:
            return True
        if (r + 1) * x <= M and (r + 2) * y <= M:
            return True
    return False


def GS(M, r):
    return [d for d in range(2, M + 1) if not packable(d, M, r)]


def main():
    r = int(sys.argv[1]) if len(sys.argv) > 1 else 9
    n = int(sys.argv[2]) if len(sys.argv) > 2 else 8
    Mmax = r * r * (r + 2) + 200   # Lemma GS: empty for M >= r^2 (r+2); scan past it as a check
    total = 0
    last_nonempty = 0
    for M in range(r + 2, Mmax + 1):
        G = GS(M, r)
        if G:
            last_nonempty = M
        if M in G and len(G) >= n:
            rest = [d for d in G if d != M]
            sets = list(combinations(rest, n - 1))
            total += len(sets)
            print(f"# M {M} |GS| {len(G)} sets {len(sets)} GS {G}")
            for s in sets:
                print("A " + " ".join(map(str, s + (M,))))
    print(f"# r {r} n {n} scanned {r+2} <= M <= {Mmax}: last M with GS(M;r) nonempty = {last_nonempty}; total sets {total}")


if __name__ == "__main__":
    main()
