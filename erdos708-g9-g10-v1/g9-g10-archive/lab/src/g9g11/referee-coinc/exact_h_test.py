#!/usr/bin/env python3
"""Referee 286-R: brute-force soundness test of Lemma C certificates on small instances.
Random sets A (n = 2..9 elements, M = max A in [6, MMAX]); both the author's C program and the referee's
Rust program (lcv) are run at T; for every OK claim we compute the exact h(A, I) over many windows I
(all starts 1..S0, random starts, and starts crafted so the window holds a multiple of the lcm of 2-4 random
divisors of elements, which forces coinciding multiples) and check h <= val <= T.
Usage: exact_h_test.py SEED ITERS MMAX COINC LCV"""
import random, subprocess, sys
from math import gcd

seed, iters, mmax = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
coinc, lcv = sys.argv[4], sys.argv[5]
rnd = random.Random(seed)

def factor(x):
    f = {}
    q = 2
    while q * q <= x:
        while x % q == 0:
            f[q] = f.get(q, 0) + 1; x //= q
        q += 1
    if x > 1: f[x] = f.get(x, 0) + 1
    return f

def exact_h(A, s, M, cap):
    """least |B|, B subset of [s, s+M-1], prod A | prod B; returns cap+1 if more than cap."""
    need = {}
    for a in A:
        for p, e in factor(a).items(): need[p] = need.get(p, 0) + e
    primes = sorted(need)
    vecs = []
    for y in range(s, s + M):
        v = []
        for p in primes:
            c = 0; z = y
            while z % p == 0: z //= p; c += 1
            v.append(min(c, need[p]))
        if any(v): vecs.append(tuple(v))
    best = [cap + 1]
    def lb(deficit):
        # each element adds at most max exponent per prime
        r = 0
        for i, d in enumerate(deficit):
            if d > 0:
                mx = max(v[i] for v in vecs)
                if mx == 0: return 10**9
                r = max(r, -(-d // mx))
        return r
    def rec(deficit, used, depth):
        # used = elements chosen or excluded in this branch (an element tried as a sibling earlier is excluded
        # afterwards: every solution containing it was already explored), so each subset is visited once
        if all(d <= 0 for d in deficit):
            best[0] = min(best[0], depth); return
        if depth + lb(deficit) >= best[0]: return
        # branch on the prime with the largest deficit: some chosen element must contain it
        i = max(range(len(deficit)), key=lambda j: deficit[j])
        tried = []
        for k, v in enumerate(vecs):
            if k in used or v[i] == 0: continue
            nd = [max(0, d - x) for d, x in zip(deficit, v)]
            used.add(k); rec(nd, used, depth + 1)
            tried.append(k)            # stays in used: excluded for the later siblings
            if best[0] <= depth + 1: break
        for k in tried: used.discard(k)
    rec([need[p] for p in primes], set(), 0)
    return best[0]

def run(prog, args, lines):
    r = subprocess.run([prog] + args, input="".join(lines), capture_output=True, text=True,
                       env={"NREQ": "0"}, timeout=3600)
    return r.stdout.strip().split("\n")

cases = []
for it in range(iters):
    n = rnd.randint(2, 9)
    if it % 2 == 0:
        M = rnd.randint(6, mmax)
        pool = list(range(2, M))
    else:  # dense: products of two primes (and a few prime powers) from a small pool, like the residual sets
        ps = [p for p in range(2, mmax) if all(p % q for q in range(2, p))]
        k = rnd.randint(2, 5); pr = rnd.sample(ps[:8], k)
        pool = sorted({a * b for a in pr for b in pr if a * b <= mmax} | {a for a in pr})
        if len(pool) < n: continue
        M = pool[-1]; pool = pool[:-1]
    if n - 1 > len(pool): continue
    A = sorted(rnd.sample(pool, n - 1) + [M])
    T = rnd.choice([n, n + 1, n + 1, n - 1, max(1, n - 2)])
    cases.append((A, T))

viol = 0; okc = 0; windows = 0; disagree = 0
for A, T in cases:
    line = " ".join(map(str, A)) + "\n"
    oc = run(coinc, [str(T), "2000000", "0"], [line])[0]   # NREQ 0: any number of elements (fixed program)
    ol = run(lcv, ["check", str(T), "2000000"], [line])[0]
    kc = oc.split()[0]; kl = ol.split()[0]
    vc = int(oc.split("val=")[1].split()[0]); vl = int(ol.split("val=")[1].split()[0])
    if (kc, vc) != (kl, vl):
        disagree += 1; print("DISAGREE", A, T, oc, "|", ol)
    if kc != "OK" and kl != "OK": continue
    okc += 1
    v = min(vc if kc == "OK" else 99, vl if kl == "OK" else 99)
    M = max(A)
    divs = sorted({d for a in A for d in range(2, a + 1) if a % d == 0})
    starts = set(range(1, 400))
    for _ in range(60): starts.add(rnd.randint(1, 10**12))
    for _ in range(140):
        L = 1
        for _ in range(rnd.randint(2, 4)):
            q = rnd.choice(divs); L = L * q // gcd(L, q)
        s = L * rnd.randint(1, 10**6) - rnd.randint(0, M - 1)
        if s >= 1: starts.add(s)
    for s in starts:
        h = exact_h(A, s, M, v)
        windows += 1
        if h > v:
            viol += 1
            print("VIOLATION", A, "T", T, "claimed", v, "window start", s, "exact h", h, flush=True)
    print("case", A, "T", T, "val", v, "windows so far", windows, "violations", viol, flush=True)
print(f"seed={seed} cases={len(cases)} OK-claims={okc} windows={windows} violations={viol} disagreements={disagree}")
