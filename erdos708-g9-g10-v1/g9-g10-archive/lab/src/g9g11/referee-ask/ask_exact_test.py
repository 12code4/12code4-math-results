#!/usr/bin/env python3
"""Referee 284-B-R: brute-force soundness test of the ask game.  Random sets (n = 2..9, M <= MMAX, half of
them dense products of a few small primes); game value V from the author's C++ askgame (T = 0) and from the
referee's askref.py; they must agree; for every set with a value, exact h(A, I) over many windows I (all
starts 1..399, 60 random starts, 140 starts crafted to hold a multiple of the lcm of 2-4 divisors) must be <= V.
Usage: ask_exact_test.py SEED ITERS MMAX ASKGAME ASKREF"""
import random, subprocess, sys
from math import gcd
from exh_lib import exact_h
seed, iters, mmax, ask, ref = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4], sys.argv[5]
rnd = random.Random(seed)
def val(cmd, A):
    o = subprocess.run(cmd, input=" ".join(map(str, A)) + "\n", capture_output=True, text=True, timeout=3600).stdout
    t = [l for l in o.split("\n") if l.startswith("V ") or l.startswith("LIMIT") or l.startswith("TIMEOUT")][0].split()
    return int(t[1]) if t[0] == "V" and t[1].isdigit() else None
viol = dis = windows = decided = skipped = 0
for it in range(iters):
    n = rnd.randint(2, 9) if it % 3 else 9
    if it % 2 == 0:
        M = rnd.randint(6, mmax); pool = list(range(2, M))
    else:
        ps = [p for p in range(2, mmax) if all(p % q for q in range(2, p))]
        pr = rnd.sample(ps[:8], rnd.randint(2, 5))
        pool = sorted({a * b for a in pr for b in pr if a * b <= mmax} | set(pr))
        if len(pool) < n: continue
        M = pool[-1]; pool = pool[:-1]
    if n - 1 > len(pool): continue
    A = sorted(rnd.sample(pool, n - 1) + [M])
    va = val([ask, "0", "2000000"], A); vr = val(["python3", ref, "0", "300000"], A)
    if va is not None and vr is not None and va != vr: dis += 1; print("DISAGREE", A, va, vr, flush=True)
    v = min(x for x in (va, vr, 99) if x is not None)
    if v == 99: skipped += 1; continue
    decided += 1
    divs = sorted({d for a in A for d in range(2, a + 1) if a % d == 0})
    starts = set(range(1, 400))
    for _ in range(60): starts.add(rnd.randint(1, 10**12))
    for _ in range(140):
        L = 1
        for _ in range(rnd.randint(2, 4)):
            q = rnd.choice(divs); L = L * q // gcd(L, q)
        s = L * rnd.randint(1, 10**6) - rnd.randint(0, M - 1)
        if s >= 1: starts.add(s)
    hmax = 0
    for s in starts:
        h = exact_h(A, s, M, v); windows += 1; hmax = max(hmax, h)
        if h > v: viol += 1; print("VIOLATION", A, "value", v, "start", s, "exact h", h, flush=True)
    print("case n=%d" % len(A), A, "value", v, "max h seen", hmax, "windows", windows, "viol", viol, flush=True)
print(f"seed={seed} decided={decided} skipped={skipped} windows={windows} violations={viol} disagreements={dis}")
