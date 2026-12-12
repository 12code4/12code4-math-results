"""refg7m_front_m2_claude.py -- independent re-derivation of the Theorem F frontier (Entry 150, §5)
for one M by brute-force enumeration of the family A(M) (referee, machine 2; own code).

A(M): 7-sets {d_1 < ... < d_6 < M} with every d_i composite, M/9 < d_i < M, {d_i, M} not
W'-packable at (u, k) = (g(5), 3) = (6, 3), and at most one d_i in (M/9, M/7].
W'-packable at (u, k) [Entry 17/18 definition as used by the Peeling Lemma and Lemma PM]: the prime
factors (with multiplicity) split into m <= k uncapped single primes and k - m capped pieces whose
products are <= floor(M/(u+1)), ..., floor(M/(u+k-m)).  Here: exhaustive over every choice of the
uncapped primes (any subset, not only the largest) and every assignment to bins.

Prints: the pool; the exact Pareto frontier of (core_{P0}(A), k_{P0}(A)) over all of A(M), found by
listing every A; and writes the frontier as checker input lines "M t p e ..." (t = 9 - k) to OUT.
usage: python3 refg7m_front_m2_claude.py M P0 OUT
"""
import sys, itertools, collections


def factor(n):
    f = []
    d = 2
    while d * d <= n:
        while n % d == 0:
            f.append(d); n //= d
        d += 1
    if n > 1:
        f.append(n)
    return f


def isprime(n):
    return n > 1 and factor(n) == [n]


def packable(ps, M, u, k):
    ps = list(ps)
    n = len(ps)
    for m in range(0, min(k, n) + 1):
        s = k - m
        for unc in itertools.combinations(range(n), m):
            rest = [ps[i] for i in range(n) if i not in unc]
            if not rest:
                return True
            if s == 0:
                continue
            caps = [M // (u + j) for j in range(1, s + 1)]
            for assign in itertools.product(range(s), repeat=len(rest)):
                prod = [1] * s
                for p, b in zip(rest, assign):
                    prod[b] *= p
                if all(sorted(prod, reverse=True)[j] <= caps[j] for j in range(s)):
                    return True
    return False


def main():
    M, P0, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    small = [p for p in range(2, P0) if isprime(p)]
    pool = [d for d in range(2, M) if 9 * d > M and not isprime(d)
            and not packable(factor(d) + factor(M), M, 6, 3)]
    print('M', M, 'pool', len(pool), pool, flush=True)

    def ck(n):
        f = collections.Counter(factor(n))
        return tuple(f.get(p, 0) for p in small) + (sum(e for p, e in f.items() if p >= P0),)
    vec = {d: ck(d) for d in pool + [M]}
    low = {d: 7 * d <= M for d in pool}
    pairs = set()
    nsets = 0
    for S in itertools.combinations(pool, 6):
        if sum(low[d] for d in S) > 1:
            continue
        nsets += 1
        v = vec[M]
        for d in S:
            v = tuple(a + b for a, b in zip(v, vec[d]))
        pairs.add(v)
    # Pareto-maximal pairs
    P = sorted(pairs, key=lambda s: -sum(s))
    front = []
    for s in P:
        if not any(all(a >= b for a, b in zip(f, s)) for f in front):
            front.append(s)
    print('sets', nsets, 'distinct pairs', len(pairs), 'frontier', len(front), flush=True)
    with open(out, 'w') as f:
        for s in sorted(front):
            t = 9 - s[-1]
            f.write('%d %d %s\n' % (M, t, ' '.join('%d %d' % (p, e) for p, e in zip(small, s[:-1]) if e)))


if __name__ == '__main__':
    main()
