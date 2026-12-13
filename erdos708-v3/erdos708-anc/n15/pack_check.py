#!/usr/bin/env python3
"""Erdos #708, n = 15 cells M in {113,115,116,118,119} (lead program).

Checks, straight from the definitions, that each M is
  (a) packable at (u,k) = (28,2) in the sense of Appendix A (Definition def:pack), and
  (b) W'-packable at (28,2) (Definition def:dW), i.e. M is not in GS(M;28),
by exhaustive search over all choices of at most two pieces. With g(14) <= 28
(Theorem thm:small), Lemma lem:peel applied to a = M gives h(A,I) <= 30 for every
15-set A with max A = M and every window I of length M.
Also lists every M in [113, 224] (n^2/2 <= M < n^2) at n = 15 that is NOT packable,
as a cross-check against the paper's statement that only 114, 117, 120 are GS-feasible
in the strip [n^2/2, 0.55 n^2).
"""
from itertools import combinations_with_replacement

def isprime(x):
    if x < 2: return False
    i = 2
    while i * i <= x:
        if x % i == 0: return False
        i += 1
    return True

def packings(G, M, u, k, wprime):
    """All piece lists (qs, ps) with s+m <= k, prod divisible by G.
    q-pieces: integers >= 2 (composite only if wprime) sorted decreasingly with
      Appendix A: q_(i) <= M/(u+i)   (i.e. (u+i)*q <= M)
      W':         floor(M/q_(i)) >= u+i  (same thing for integers)
    p-pieces: primes (any size; only primes dividing G can help, but we allow all <= M)."""
    found = []
    primes = [p for p in range(2, M + 1) if isprime(p)]
    qcand = [q for q in range(2, M + 1) if (not wprime or not isprime(q))]
    for s in range(0, k + 1):
        for m in range(0, k - s + 1):
            for qs in combinations_with_replacement(sorted(qcand, reverse=True), s):
                qs = sorted(qs, reverse=True)
                if any(M // q < u + i + 1 for i, q in enumerate(qs)):
                    continue
                for ps in combinations_with_replacement(primes, m):
                    prod = 1
                    for x in list(qs) + list(ps):
                        prod *= x
                    if prod % G == 0:
                        found.append((tuple(qs), tuple(ps)))
    return found

def minimal(pk):
    # keep packings with fewest pieces, report a few
    pk.sort(key=lambda t: (len(t[0]) + len(t[1]), t))
    return pk[:3]

if __name__ == "__main__":
    n, u, k = 15, 28, 2
    print("n=15, u=2n-2=28, k=2")
    for M in (113, 115, 116, 118, 119):
        a = packings(M, M, u, k, wprime=False)
        w = packings(M, M, u, k, wprime=True)
        print(f"M={M}: AppA-packable={bool(a)} ex={minimal(a)} | W'-packable={bool(w)} ex={minimal(w)}")
        assert a and w
    # cross-check: GS-feasible M in [113, 0.55*225) at n=15 (M not W'-packable)
    feas = [M for M in range(113, 224) if not packings(M, M, u, k, wprime=True)]
    print("M in [113,223] with M in GS(M;28) (not W'-packable):", feas)
