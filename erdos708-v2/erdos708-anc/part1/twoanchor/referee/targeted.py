# Instances built around the 2200 (n, M, d) where Q^1_d fails (Q^1'_d used instead).
import random, time
from math import lcm
import q1
from construct import run, classify
from diag import hall_slacks
rng = random.Random(708)
pairs = []
for n in range(15, 36):
    R1 = q1.R_least(n, 2)
    for M in range(n*n, R1*R1):
        for d in q1.admissible(n, M):
            if not q1.Q1(d, n, M): pairs.append((n, M, d))
for n in range(45, 49):
    R1 = q1.R_least(n, 2)
    for M in range(n*n, R1*R1):
        for d in q1.admissible(n, M):
            if not q1.Q1(d, n, M): pairs.append((n, M, d))
print("pairs", len(pairs))
runs = fails = 0; minh3 = None; minhv = None; bad = []
t0 = time.time()
for (n, M, d) in pairs:
    cl = {a: classify(a, n, M) for a in range(2, M + 1)}
    byd = {}
    for a, k in cl.items():
        if k[0] == "3": byd.setdefault(k[1], []).append(a)
    for trial in range(2):
        A = set(byd[d]) | {M}
        others = [e for e in byd if e != d]; rng.shuffle(others)
        for e in others:
            for a in byd[e]:
                if len(A) < n: A.add(a)
        pool = list(range(2, M))
        while len(A) < n: A.add(rng.choice(pool))
        A = sorted(A)
        if len(A) > n: A = sorted(set(rng.sample(sorted(set(A) - {M}), n - 1)) | {M})
        L = d
        for e in others[:2]: L = lcm(L, e)
        Xs = [rng.randint(0, 10**9)] + [max(0, L * rng.randint(1, 99) - 1 - off) for off in (0, 1, M // 2, M - 1, rng.randint(0, M - 1))]
        for X in Xs:
            r = run(A, X, rng=random.Random(rng.random()))
            runs += 1
            if not r["ok"]: fails += 1; bad.append(r)
            h3, hv, _, _ = hall_slacks(A, X, rng=random.Random(rng.random()))
            if h3 is not None and (minh3 is None or h3 < minh3): minh3 = (h3, n, M, d, X) if False else h3
            if hv is not None and (minhv is None or hv < minhv): minhv = hv
            if (h3 is not None and h3 < 2) or (hv is not None and hv < 2): bad.append((n, M, d, A, X, h3, hv))
print("runs", runs, "fails", fails, "min H3' slack", minh3, "min HV' slack", minhv, "bad", len(bad), "time", round(time.time() - t0))
for b in bad[:5]: print(b)
