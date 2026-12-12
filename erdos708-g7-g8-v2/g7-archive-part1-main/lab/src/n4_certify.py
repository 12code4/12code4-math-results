"""Erdős #708, n = 4: the finite verifications used in notes/n4-theory-opus.md.

Lemma W (notes, §1) reduces "h <= 5" to x-independent *packability* statements:
an integer G is W-packable with r blocked elements and k slots if G divides
q_1 ... q_s * p_1 ... p_m with s + m <= k, q_i <= M/(r+i) (some order), and
p_j primes with p_j^2 > M.  `packable(G, M, r, k)` decides this exactly
(over all factorisations of G into prime atoms).

Checks (all x-independent):
  --small   : for 12 <= M <= 59, conditions C3, C2a, C2b, C1 of the notes (§5).
  --casea   : for 60 <= M < 3456, every self-covering 4-set in (M/2, M] that
              contains an element 2^a 3^b (a <= 6, b <= 3) has P/L W-packable
              with r = 1, k = 4 (case (a) of Theorem 4).
  --m11     : exact max_I h(A, I) over all A with max(A) = 11 (uses the
              independent DP solver of referee_check.py).
  --quick   : smoke test (tiny ranges), a few seconds.

Run in the cloud, not on the owner's PC (CLAUDE.md).  Reference timings on the
owner's PC (one-off, 2026-10-14): --small 10 s, --casea 34 s, --m11 7 s.
"""
import itertools
import math
import os
import sys
import time
from math import gcd, prod


def factor(n):
    out, p = [], 2
    while p * p <= n:
        while n % p == 0:
            out.append(p)
            n //= p
        p += 1
    if n > 1:
        out.append(n)
    return out


def packable(G, M, r, k):
    """Lemma W packability of G with r blocked elements and k slots."""
    if G == 1:
        return True
    atoms = sorted(factor(G), reverse=True)
    big = [p for p in atoms if p * p > M]
    small = [p for p in atoms if p * p <= M]
    for nb in range(len(big), -1, -1):          # nb large primes used as free slots
        rest = small + big[nb:]
        s = k - nb
        if s < 0:
            continue
        found = [False]

        def rec(i, bins):
            if found[0]:
                return
            if i == len(rest):
                bs = sorted((b for b in bins if b > 1), reverse=True)
                if all(bs[j] <= M // (r + 1 + j) for j in range(len(bs))):
                    found[0] = True
                return
            seen = set()
            for j in range(s):
                if bins[j] in seen:
                    continue
                seen.add(bins[j])
                bins[j] *= rest[i]
                if bins[j] <= M // (r + 1):
                    rec(i + 1, bins)
                bins[j] //= rest[i]

        rec(0, [1] * s)
        if found[0]:
            return True
    return False


def g3(x, y, z):
    return x * y * z // math.lcm(x, y, z)


def check_small(Ms):
    """C3, C2a, C2b, C1 for each M in Ms; returns {M: (C3, C2a, C2b, C1)}."""
    res = {}
    for M in Ms:
        lo = M // 2 + 1
        c3 = all(packable(g, M, 3, 2) for g in range(2, M // 2 + 1))
        c2a = all(packable(g3(x, y, z), M, 2, 3)
                  for x, y, z in itertools.combinations(range(2, M + 1), 3))
        hi = range(lo, M + 1)
        c2b = all(packable(gcd(a, b) * gcd(c, d), M, 2, 3)
                  for a, b, c, d in itertools.permutations(hi, 4) if a < b and c < d)
        c1 = all(packable(prod(A) // math.lcm(*A), M, 1, 4)
                 for A in (t + (M,) for t in itertools.combinations(range(lo, M), 3)))
        res[M] = (c3, c2a, c2b, c1)
    return res


def check_casea(Mlo, Mhi):
    """Case (a): self-covering 4-sets in (M/2, M] containing some 2^a 3^b (a<=6, b<=3)."""
    N = Mhi + 1
    spf = list(range(N + 1))
    for i in range(2, int(N ** 0.5) + 1):
        if spf[i] == i:
            for j in range(i * i, N + 1, i):
                if spf[j] == j:
                    spf[j] = i

    def comps(n):
        out = {}
        while n > 1:
            p = spf[n]
            e = 0
            while n % p == 0:
                n //= p
                e += 1
            out[p] = e
        return out

    C = {n: comps(n) for n in range(2, N + 1)}

    def uncovered(S):
        req = 1
        for i, a in enumerate(S):
            for p, e in C[a].items():
                if not any(C[b].get(p, 0) >= e for j, b in enumerate(S) if j != i):
                    req = math.lcm(req, p ** e)
        return req

    smooth = sorted({2 ** a * 3 ** b for a in range(7) for b in range(4)})
    seen, fails = set(), []
    for M in range(Mlo, Mhi + 1):
        lo = M // 2 + 1
        for x0 in (x for x in smooth if lo <= x <= M):
            base = [x0] if x0 == M else [x0, M]
            cand = [n for n in range(lo, M) if n != x0]

            def rec(chosen, start, k):
                if k == 1:
                    req = uncovered(chosen)
                    if req > M:
                        return
                    c0 = ((max(start, lo) + req - 1) // req) * req
                    for c in range(c0, M, req):
                        if c == x0 or c in chosen:
                            continue
                        A = tuple(sorted(chosen + [c]))
                        if A in seen or uncovered(list(A)) != 1:
                            continue
                        seen.add(A)
                        if not packable(prod(A) // math.lcm(*A), M, 1, 4):
                            fails.append(A)
                    return
                for b in cand:
                    if b >= start:
                        rec(chosen + [b], b + 1, k - 1)

            rec(base, lo, 4 - len(base))
    return len(seen), fails


def check_exact(M):
    """Exact max over A (max(A) = M, |A| = 4) and all windows, via referee_check.h_dp."""
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from referee_check import h_dp, demand, capped_vec
    best = (0, None)
    for rest in itertools.combinations(range(2, M), 3):
        A = list(rest) + [M]
        e = demand(A)
        ps = sorted(e)
        P = prod(p ** e[p] for p in ps)
        vecs = [capped_vec(t, ps, e) for t in range(1, P + M + 1)]
        memo = {}
        for lo in range(1, P + 1):
            key = tuple(sorted(v for v in vecs[lo - 1:lo - 1 + M] if any(v)))
            if key not in memo:
                memo[key] = h_dp(A, lo)[0]
        h = max(memo.values())
        if h > best[0]:
            best = (h, A)
    return best


if __name__ == "__main__":
    t0 = time.time()
    if "--quick" in sys.argv:
        r = check_small(range(12, 20))
        print("small 12..19 all pass:", all(all(v) for v in r.values()))
        print("case (a) 60..120 (sets, fails):", check_casea(60, 120))
        print("exact max h, max(A) = 9:", check_exact(9))
    if "--small" in sys.argv:
        r = check_small(range(12, 60))
        print("failing M in 12..59:", {M: v for M, v in r.items() if not all(v)})
    if "--casea" in sys.argv:
        print("case (a) 60..3455 (sets, fails):", check_casea(60, 3455))
    if "--m11" in sys.argv:
        print("exact max h, max(A) = 11:", check_exact(11))
    print("seconds", round(time.time() - t0, 1))
