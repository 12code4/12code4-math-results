"""Erdős #708 — independent referee checker (Opus referee agent, 2026-10-14).

Deliberately does NOT reuse h_small.py.  Method: exact 0/1 dynamic programming
over capped residual-demand vectors.

  h(A, I) = min{ |B| : B ⊆ I, prod(A) | prod(B) },  I = {lo, ..., lo + max(A) - 1}.

Each t in I is replaced by its capped valuation vector v(t) = (min(v_p(t), e_p))_p,
e_p = v_p(prod A).  The DP state is the residual demand vector r (componentwise
0..e_p); processing the elements of I one at a time ("take t at most once") and
keeping dp[r] = fewest elements used so far to reach residual r gives the exact
minimum over SETS B (distinct elements), because every element is offered once.
Witnesses are reconstructed from parent pointers and re-checked with exact big
integers (prod(B) % prod(A) == 0).

Second, proof-style certificate for the hub examples: list every element of I
divisible by two distinct primes of A, and every element divisible by p^2, so
the hand lower-bound argument in the journal can be read off directly.

Usage:
  python referee_check.py            # the three journal examples (< 1 s)
  python referee_check.py --table    # also re-derives the tiny exhaustive table
                                     # (n=2, M<=16; n=3, M<=13; n=4, M<=10) — slower
"""
import itertools
import sys
import time
from math import prod


def factorize(n):
    out, p = {}, 2
    while p * p <= n:
        while n % p == 0:
            out[p] = out.get(p, 0) + 1
            n //= p
        p += 1 if p == 2 else 2
    if n > 1:
        out[n] = out.get(n, 0) + 1
    return out


def demand(A):
    e = {}
    for a in A:
        for p, k in factorize(a).items():
            e[p] = e.get(p, 0) + k
    return e


def capped_vec(t, ps, e):
    v = []
    for p in ps:
        c = 0
        while c < e[p] and t % p == 0:
            t //= p
            c += 1
        v.append(c)
    return tuple(v)


def h_dp(A, lo):
    """Exact h(A, I) with I = [lo, lo+M-1] by 0/1 DP; returns (h, witness B)."""
    M = max(A)
    e = demand(A)
    ps = sorted(e)
    start = tuple(e[p] for p in ps)
    zero = tuple(0 for _ in ps)
    dp = {start: (0, None)}          # residual -> (count, parent-link)
    for t in range(lo, lo + M):
        v = capped_vec(t, ps, e)
        if not any(v):
            continue
        new = dict(dp)
        for r, (c, link) in dp.items():
            r2 = tuple(max(0, a - b) for a, b in zip(r, v))
            if r2 == r:
                continue
            if r2 not in new or new[r2][0] > c + 1:
                new[r2] = (c + 1, (t, r, link))
        dp = new
    if zero not in dp:
        raise AssertionError("prod(A) must divide prod(I)")
    h, link = dp[zero][0], dp[zero][1]
    # reconstruct: link = (t, previous residual, previous link) chains are
    # snapshots, so walk them directly
    B = []
    while link is not None:
        t, _, link = link
        B.append(t)
    B.sort()
    assert len(B) == h
    assert prod(B) % prod(A) == 0, "witness fails exact divisibility"
    assert all(lo <= b < lo + M for b in B) and len(set(B)) == len(B)
    return h, B


def certificate(A, lo):
    """Elements of I divisible by two distinct primes of A, or by p^2."""
    M = max(A)
    e = demand(A)
    ps = sorted(e)
    multi, squares = [], {p: [] for p in ps}
    for t in range(lo, lo + M):
        div = [p for p in ps if t % p == 0]
        if len(div) >= 2:
            multi.append((t, div))
        for p in ps:
            if t % (p * p) == 0:
                squares[p].append(t)
    return e, multi, squares


def report(name, A, lo):
    M = max(A)
    h, B = h_dp(A, lo)
    e, multi, squares = certificate(A, lo)
    print(f"{name}: A={A}, I=[{lo},{lo + M - 1}] (|I|={M}), demands e_p={e}")
    print(f"   h = {h}, witness B = {B}  (prod(B) % prod(A) == 0 checked)")
    print(f"   elements divisible by >=2 primes of A: {multi}")
    print(f"   elements divisible by p^2: { {p: s for p, s in squares.items()} }")
    return h


def worst_dp(n, Mmax):
    best = (0, None)
    for M in range(n + 1, Mmax + 1):
        for rest in itertools.combinations(range(2, M), n - 1):
            A = list(rest) + [M]
            e = demand(A)
            ps = sorted(e)
            P = prod(p ** e[p] for p in ps)   # = prod(A); period in lo
            # memo on the multiset of nonzero capped vectors of the window
            seen = {}
            vecs = [capped_vec(t, ps, e) for t in range(1, P + M + 1)]
            for lo in range(1, P + 1):
                key = tuple(sorted(v for v in vecs[lo - 1:lo - 1 + M] if any(v)))
                if key not in seen:
                    seen[key] = h_dp(A, lo)[0]
                if seen[key] > best[0]:
                    best = (seen[key], (A, lo))
    return best


if __name__ == "__main__":
    t0 = time.time()
    assert report("ErSu n=3", [77, 91, 143], 5935) == 4
    assert report("hub n=4 ", [299, 323, 391, 437], 96359) == 5
    assert report("n=4 #2  ", [13, 77, 91, 143], 5935) == 5
    if "--table" in sys.argv:
        for n, Mmax in [(2, 16), (3, 13), (4, 10)]:
            print(f"n={n}, M<={Mmax}: max h =", worst_dp(n, Mmax))
    print("seconds", round(time.time() - t0, 2))
