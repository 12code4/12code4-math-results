"""refA: brute-force test of the base layer, written from the statements only.
 - inequality (K): e_p(S) <= sum_{t in I} v_p(t) for windows of length L >= max S
 - Lemma W' / general Peeling Lemma: for any T subset of S (T may contain max S), any window I of length L >= max S,
       h(S, I) <= h(S\\T, I) + kappa_L(prod T; h(S\\T, I))
   kappa_L(G; h) = least k with G = product of k factors, each 1, a prime, or composite, the composites sorted
   decreasingly with c_j <= L/(h+j).
 - Lemma ZK (ZR is kappa = 1): h(S, I) <= h(S\\a, I) + max(1, kappa_L(r_S(a); h(S\\a, I))).
 - Lemma PM form: h(S, I) <= g-bound of S\\T on a sub-window + kappa (implied by the above with monotonicity).
Exact h by 0/1 knapsack over capped valuation vectors.
usage: python3 peel_brute.py NTRIALS SEED
"""
import sys, random, itertools
from functools import lru_cache
from math import prod


def factor(n):
    f = {}; d = 2
    while d * d <= n:
        while n % d == 0:
            f[d] = f.get(d, 0) + 1; n //= d
        d += 1
    if n > 1:
        f[n] = f.get(n, 0) + 1
    return f


def is_prime(n):
    return n > 1 and factor(n) == {n: 1}


def h_exact(S, I):
    dem = {}
    for a in S:
        for p, e in factor(a).items():
            dem[p] = dem.get(p, 0) + e
    ps = sorted(dem); target = tuple(dem[p] for p in ps)
    if not ps:
        return 0
    vecs = []
    for t in I:
        v = []
        for p in ps:
            k = 0; tt = t
            while tt % p == 0 and k < dem[p]:
                tt //= p; k += 1
            v.append(k)
        if any(v):
            vecs.append(tuple(v))
    best = {tuple(0 for _ in ps): 0}
    for v in vecs:
        new = dict(best)
        for st, c in best.items():
            ns = tuple(min(a + b, m) for a, b, m in zip(st, v, target))
            if new.get(ns, 10 ** 9) > c + 1:
                new[ns] = c + 1
        best = new
    return best.get(target, None)


@lru_cache(maxsize=None)
def mult_partitions(n, minf=2):
    """unordered factorisations of n into factors >= minf (non-decreasing)"""
    res = [()] if n == 1 else []
    d = minf
    while d <= n:
        if n % d == 0:
            for rest in mult_partitions(n // d, d):
                res.append((d,) + rest)
        d += 1
        if d * d > n and d < n:
            d = n
    return tuple(res)


def kappa(G, h, L):
    if G == 1:
        return 0
    best = None
    for part in mult_partitions(G):
        comps = sorted([q for q in part if not is_prime(q)], reverse=True)
        if all((h + j + 1) * c <= L for j, c in enumerate(comps)):
            k = len(part)
            if best is None or k < best:
                best = k
    return best


def shared(a, S):
    others = [b for b in S if b != a]
    r = 1
    for p, e in factor(a).items():
        if any(b % p == 0 for b in others):
            r *= p ** e
    return r


def main():
    N, seed = int(sys.argv[1]), int(sys.argv[2])
    rnd = random.Random(seed)
    viol = {'K': 0, 'peel': 0, 'zk': 0, 'ctrl_peel_k_minus_1': 0, 'ctrl_tight': 0}; cnt = {'K': 0, 'peel': 0, 'zk': 0, 'peelmax': 0}
    for trial in range(N):
        n = rnd.randint(2, 5)
        mx = rnd.randint(n + 1, 36)
        S = set([mx])
        pool = list(range(2, mx))
        if rnd.random() < 0.5:  # smooth-biased
            pool = [x for x in pool if max(factor(x)) <= 7] or pool
        while len(S) < n and pool:
            S.add(rnd.choice(pool))
        S = tuple(sorted(S))
        L = mx + rnd.choice([0, 0, 0, 1, 2, 5])
        x = rnd.choice([0, rnd.randint(0, 50000), rnd.randint(0, 10 ** 7)])
        I = list(range(x + 1, x + L + 1))
        hS = h_exact(S, I)
        # (K)
        dem = {}
        for a in S:
            for p, e in factor(a).items():
                dem[p] = dem.get(p, 0) + e
        for p, e in dem.items():
            cnt['K'] += 1
            tot = 0
            for t in I:
                while t % p == 0:
                    t //= p; tot += 1
            if e > tot:
                viol['K'] += 1
        memo = {}
        def hsub(Ssub):
            if Ssub not in memo:
                memo[Ssub] = h_exact(Ssub, I)
            return memo[Ssub]
        for r in range(1, len(S) + 1):
            for T in itertools.combinations(S, r):
                rest = tuple(a for a in S if a not in T)
                hr = hsub(rest)
                k = kappa(prod(T), hr, L)
                cnt['peel'] += 1
                if max(S) in T:
                    cnt['peelmax'] += 1
                if k >= 1 and hS > hr + k - 1:
                    viol['ctrl_peel_k_minus_1'] += 1
                if hS == hr + k:
                    viol['ctrl_tight'] += 1
                if hS > hr + k:
                    viol['peel'] += 1
                    print('PEEL VIOLATION', S, I[0], L, T, hS, hr, k)
        for a in S:
            rest = tuple(b for b in S if b != a)
            hr = hsub(rest)
            k = kappa(shared(a, S), hr, L)
            cnt['zk'] += 1
            if hS > hr + max(1, k):
                viol['zk'] += 1
                print('ZK VIOLATION', S, I[0], L, a, hS, hr, k)
    print('counts', cnt, 'violations', viol)


if __name__ == '__main__':
    main()
