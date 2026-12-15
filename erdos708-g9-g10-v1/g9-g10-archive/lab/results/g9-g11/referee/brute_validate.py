"""Brute force over consecutive windows x+1..x+M (true valuations) vs ref_hmax max mode."""
import random, subprocess, sys, time
from functools import reduce
def fac(n):
    f = {}; d = 2
    while d * d <= n:
        while n % d == 0: f[d] = f.get(d, 0) + 1; n //= d
        d += 1
    if n > 1: f[n] = f.get(n, 0) + 1
    return f
def vp(x, p):
    c = 0
    while x % p == 0: x //= p; c += 1
    return c
def h_window(e, x, M):
    ps = sorted(e)
    vecs = set()
    for t in range(x + 1, x + M + 1):
        v = tuple(min(vp(t, p), e[p]) for p in ps)
        if any(v): vecs.add(v)  # duplicates irrelevant? no - multiplicity matters
    # multiplicity matters: use list
    vl = []
    for t in range(x + 1, x + M + 1):
        v = tuple(min(vp(t, p), e[p]) for p in ps)
        if any(v): vl.append(v)
    start = tuple(e[p] for p in ps)
    # exact: DP over subsets via BFS on (remaining) with elements used at most once -> use index order
    from itertools import combinations
    k = 0
    if not any(start): return 0
    states = {start: -1}  # remaining -> min last index (for dominance we keep smallest last index)
    frontier = {(start, -1)}
    while True:
        k += 1
        nf = {}
        for rem, last in frontier:
            for i in range(last + 1, len(vl)):
                nr = tuple(max(0, a - b) for a, b in zip(rem, vl[i]))
                if not any(nr): return k
                if nr not in nf or nf[nr] > i: nf[nr] = i
        frontier = set(nf.items())
        if k > 30: return 99
random.seed(int(sys.argv[1]) if len(sys.argv) > 1 else 1)
tests = []
while len(tests) < int(sys.argv[2] if len(sys.argv) > 2 else 60):
    mode = random.random() < 0.6
    if mode:  # smooth sets like GS sets
        M = random.choice([m for m in range(8, 41) if max(fac(m)) <= 5]); n = random.randint(3, 7)
        pool = [d for d in range(4, M) if max(fac(d)) <= 5]
        if len(pool) < n - 1: continue
        A = sorted(random.sample(pool, n - 1) + [M])
    else:
        M = random.randint(6, 30); n = random.randint(2, 5)
        A = sorted(random.sample(range(2, M), n - 1) + [M])
    e = {}
    for a in A:
        for p, k in fac(a).items(): e[p] = e.get(p, 0) + k
    N = 1
    for p, k in e.items():
        K = 0
        while p ** (K + 1) <= M: K += 1
        N *= p ** min(k, K + 2)
    if N > int(sys.argv[3] if len(sys.argv) > 3 else 4000): continue
    tests.append((A, e, N, M))
inp = "\n".join(" ".join(map(str, A)) for A, _, _, _ in tests) + "\n"
out = subprocess.run(["./ref_hmax", "0", "max"], input=inp, capture_output=True, text=True).stdout.strip().split("\n")
bad = 0; t0 = time.time()
for (A, e, N, M), line in zip(tests, out):
    mh = int(line.split("maxh=")[1].split()[0])
    bh = max(h_window(e, x, M) for x in range(N))
    if bh != mh: bad += 1; print("MISMATCH", A, "brute", bh, "solver", mh)
from collections import Counter
print("maxh distribution", sorted(Counter(int(l.split("maxh=")[1].split()[0]) for l in out).items()))
print("tested", len(tests), "sets; mismatches", bad, "time %.1fs" % (time.time() - t0))
