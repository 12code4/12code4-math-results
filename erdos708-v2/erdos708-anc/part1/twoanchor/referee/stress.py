import random, sys, time, json
from math import gcd, isqrt, lcm
from construct import *

def all_classes(n, M):
    return {a: classify(a, n, M) for a in range(2, M + 1)}

def finish(A, n, M, rng, pool=None):
    A = set(A); A.add(M)
    A = {a for a in A if 2 <= a <= M}
    A = set(sorted(A, key=lambda a: (a != M, rng.random()))[:n])
    pool = pool or range(2, M)
    pool = list(pool)
    while len(A) < n:
        A.add(rng.choice(pool))
    return sorted(A)

def fam_random(rng):
    n = rng.randint(15, 60); M = rng.randint(n * n, 4 * n * n)
    return finish(rng.sample(range(2, M), n - 1), n, M, rng), {}

def fam_top(rng):
    n = rng.randint(15, 60); M = rng.randint(n * n, 4 * n * n)
    return finish(rng.sample(range(M // 2 + 1, M), n - 1), n, M, rng, range(M // 2 + 1, M)), {}

def fam_c3(rng, d=None):
    for _ in range(200):
        dd = d or rng.choice([25, 35, 49, 77, 121, 21, 27, 33, 39, 51, 55, 65, 85, 91, 143, 169])
        p = SPF[dd]; u = dd // p
        lo_n = max(15, u + 1)
        hi_n = 60
        n = rng.randint(lo_n, hi_n)
        Mlo = max(n * n, u * dd); Mhi = min(4 * n * n, dd * n - 1)
        if Mlo > Mhi: continue
        M = rng.randint(Mlo, Mhi)
        cl = all_classes(n, M)
        byd = {}
        for a, k in cl.items():
            if k[0] == "3": byd.setdefault(k[1], []).append(a)
        if dd not in byd: continue
        A = set(byd[dd])
        others = [e for e in byd if e != dd]; rng.shuffle(others)
        for e in others:
            if len(A) >= n - 1: break
            for a in byd[e]:
                if len(A) >= n - 1: break
                A.add(a)
        A = finish(A, n, M, rng)
        return A, {"d": dd, "moduli": sorted(byd)}
    return fam_random(rng)

def fam_squares(rng):
    for _ in range(100):
        n = rng.randint(15, 60); M = rng.randint(n * n, 4 * n * n - 1)
        vs = [v for v in range(1, isqrt(M) + 1) if is_medium(v, n, M)]
        if not vs: continue
        A = set(v * v for v in vs)
        tv = rng.choice(vs)
        # elements whose a pair can contain tv
        for w in range(2, M // n + 1):
            if tv * w <= M and rng.random() < 0.7: A.add(tv * w)
        A = finish(A, n, M, rng)
        return A, {"target": tv, "pairmode": rng.choice(["target", "maxu", "random", "minu"])}
    return fam_random(rng)

def fam_dominant(rng):
    # try to make A tv-dominant under pairmode target: v^2 plus class-2 elements with pair through v, plus class 1/3
    for _ in range(200):
        n = rng.randint(15, 60); M = rng.randint(n * n, 4 * n * n - 1)
        vs = [v for v in range(1, isqrt(M) + 1) if is_medium(v, n, M)]
        if not vs: continue
        tv = rng.choice(vs)
        cl = all_classes(n, M)
        A = {tv * tv}
        c2v = [a for a in range(2, M + 1) if cl[a][0] == "2" and any(tv in q for q in pairs_of(a, n, M)) and a != tv * tv]
        c13 = [a for a in range(2, M + 1) if cl[a][0] in "13"]
        k = rng.randint(0, n - 1)
        A |= set(rng.sample(c2v, min(k, len(c2v))))
        # M must be in A and must not break dominance: choose M class-1/3 or with pair through tv
        okM = cl[M][0] in "13" or any(tv in q for q in pairs_of(M, n, M))
        if not okM: continue
        A.add(M)
        while len(A) < n and c13:
            A.add(rng.choice(c13))
        if len(A) < n: continue
        A = sorted(A)[:n] if M in sorted(A)[:n] else sorted(A)
        A = sorted(set(sorted(set(A) - {M}, key=lambda a: rng.random())[:n - 1]) | {M})
        if tv * tv not in A: continue
        return A, {"target": tv, "pairmode": "target"}
    return fam_random(rng)

def fam_class1(rng):
    n = rng.randint(15, 60); M = rng.randint(n * n, 4 * n * n)
    Y = M / n
    ps = [p for p in range(int(Y) + 1, M + 1) if SPF[p] == p]
    A = set()
    while len(A) < n - 1:
        p = rng.choice(ps[:5]) if rng.random() < 0.7 else rng.choice(ps)
        for c in range(1, M // p + 1):
            if len(A) < n - 1 and rng.random() < 0.8: A.add(p * c)
    return finish(A, n, M, rng), {}

def fam_divpoint(rng):
    n = rng.randint(15, 60)
    for _ in range(200):
        M = rng.randint(n * n, 4 * n * n)
        k = rng.choice([1, 2, 6, 12, 60, 360, 720, 2520, 5040, 27720])
        t = M * k
        ds = [x for x in divisors_big(t) if 2 <= x < M]
        if len(ds) >= n - 1:
            A = finish(rng.sample(ds, n - 1), n, M, rng)
            return A, {"t": t}
    return fam_random(rng)

def divisors_big(t):
    fs = {}
    x = t; d = 2
    while d * d <= x:
        while x % d == 0: fs[d] = fs.get(d, 0) + 1; x //= d
        d += 1
    if x > 1: fs[x] = fs.get(x, 0) + 1
    ds = [1]
    for p, e in fs.items(): ds = [a * p**i for a in ds for i in range(e + 1)]
    return ds

def fam_riding(rng):
    n = rng.randint(15, 60); M = rng.randint(n * n, 4 * n * n)
    A = finish(rng.sample(range(M // 2 + 1, M), n - 1), n, M, rng, range(M // 2 + 1, M))
    t = 1
    for a in A: t = lcm(t, a)
    t *= rng.choice([1, 1, 2, 3])
    h = (M - 1) // 2
    X = t - h - 1
    return A, {"X": X}

FAMS = {"random": fam_random, "top": fam_top, "c3": fam_c3, "squares": fam_squares,
        "dominant": fam_dominant, "class1": fam_class1, "divpoint": fam_divpoint, "riding": fam_riding}

def windows(A, info, rng, M):
    ws = []
    if "X" in info: ws.append(info["X"])
    ws.append(rng.randint(0, 10**6)); ws.append(rng.randint(0, 10**15))
    if "t" in info:
        t = info["t"]; off = rng.randint(0, M - 1)
        ws.append(max(0, t - 1 - off))
    if "moduli" in info and info["moduli"]:
        L = 1
        for e in rng.sample(info["moduli"], min(3, len(info["moduli"]))): L = lcm(L, e)
        L = lcm(L, info["d"])
        k = rng.randint(1, 1000)
        for off in (0, 1, M // 2, M - 1, rng.randint(0, M - 1)):
            ws.append(max(0, k * L - 1 - off))
    # aligned on lcm of a few elements
    L = 1
    for a in rng.sample(A, 3): L = lcm(L, a)
    for off in (0, M - 1, rng.randint(0, M - 1)):
        ws.append(max(0, L * rng.randint(1, 50) - 1 - off))
    return ws

if __name__ == "__main__":
    seed = int(sys.argv[1]); budget = float(sys.argv[2])
    rng = random.Random(seed)
    t0 = time.time(); stats = {}; fails = []
    while time.time() - t0 < budget:
        fam = rng.choice(list(FAMS))
        A, info = FAMS[fam](rng)
        M = max(A)
        for X in windows(A, info, rng, M):
            pm = info.get("pairmode", rng.choice(["maxu", "maxu", "random", "minu"]))
            try:
                r = run(A, X, pairmode=pm, target=info.get("target"), rng=random.Random(rng.random()))
            except AssertionError as e:
                r = {"ok": False, "why": "assert " + repr(e)[:200], "A": A, "X": X, "pm": pm}
            s = stats.setdefault(fam, {"runs": 0, "fail": 0, "R1": 0, "riding": 0, "maxnb_minus_2n": -999})
            s["runs"] += 1
            if not r["ok"]:
                s["fail"] += 1; fails.append((fam, r))
            else:
                if r["tag"] == "R1": s["R1"] += 1
                if r["kind"] == "ii": s["riding"] += 1
                s["maxnb_minus_2n"] = max(s["maxnb_minus_2n"], r["nb"] - 2 * r["n"])
    print(json.dumps(stats))
    for f in fails[:20]: print("FAIL", f)
    print("total runs", sum(s["runs"] for s in stats.values()), "fails", len(fails))
