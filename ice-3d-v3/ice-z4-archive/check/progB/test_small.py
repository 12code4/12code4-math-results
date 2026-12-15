#!/usr/bin/env python3
"""Validation (a)+(b): progB vs brute force on tiny sections, with and without split runs."""
import os, sys, subprocess, random, itertools
import numpy as np
from fractions import Fraction
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import brute, finalize

def run(cmd):
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode: raise RuntimeError(r.stderr + r.stdout)
    return r.stdout

def check(dim, L, split, tag, rng, big=True, force3=False):
    n, E = brute.build(L, dim)
    T = brute.brute_T(n, E, dim)
    N = 1 << n
    pop = np.array([bin(i).count("1") for i in range(N)])
    # (b) symmetries and popcount conservation
    sym = np.array_equal(T, T.T)
    comp = np.array_equal(T, T[::-1, ::-1])          # index of ~a is N-1-a
    nz = np.nonzero(T)
    cons = bool(np.all(pop[nz[0]] == pop[nz[1]]))
    os.makedirs("/tmp/progB_test", exist_ok=True)
    plan = f"/tmp/progB_test/plan_{tag}.txt"
    out = run([sys.executable, f"{HERE}/plan.py", str(dim), *map(str, L), "--out", plan,
               *(["--split", *map(str, split)] if split else []), "--iters", "300", "--seeds", "2", "--seed", str(rng.randrange(10**6))])
    hi = (1 << 64) - 1 if big else 1000
    V = [rng.randint(1, hi) for _ in range(N)]
    vf = f"/tmp/progB_test/V_{tag}.u64"
    np.array(V, dtype=np.uint64).tofile(vf)
    raw = f"/tmp/progB_test/raw_{tag}.txt"; dump = f"/tmp/progB_test/dump_{tag}.bin"
    env = dict(os.environ)
    if force3: env["PROGB_FORCE3"] = "1"
    r = subprocess.run([f"{HERE}/progB", plan, vf, raw, "--dump", dump], capture_output=True, text=True, env=env)
    if r.returncode: raise RuntimeError(r.stderr)
    W = np.fromfile(dump, dtype=np.uint64).reshape(N, 3)
    got = [int(w[0]) + (int(w[1]) << 64) + (int(w[2]) << 128) for w in W]
    Tl = T.tolist()
    exp = [sum(Tl[a][b] * V[a] for a in range(N)) for b in range(N)]
    ok = got == exp
    # sector maxima
    D = finalize.parse_raw(raw)
    secok = True
    for p in range(n+1):
        bs = [b for b in range(N) if pop[b] == p]
        mx = max(Fraction(exp[b], V[b]) for b in bs)
        s = D["sectors"][p]
        if Fraction(s["X"], s["V"]) != mx or Fraction(exp[s["argmax"]], V[s["argmax"]]) != mx: secok = False
    split = out.strip().split("runs=")[1].split()[0]
    nm = D["moduli"][0]
    print(f"{tag}: moduli={nm} dim={dim} L={L} n={n} runs={split} TV_exact_match={ok} sector_max_match={secok} "
          f"T=T^t:{sym} T(~a,~b)=T(a,b):{comp} popcount_conserved:{cons} maxbits(TV)={max(x.bit_length() for x in exp)}")
    return ok and secok and sym and comp and cons

if __name__ == "__main__":
    rng = random.Random(12345)
    cases = [
        (2, (4, 0, 2)), (2, (3, 1, 2)), (2, (2, 1, 3)), (2, (4, 1, 2)), (2, (8, 3, 1)), (2, (3, 0, 3)),
        (3, (2, 1, 2, 1, 1, 1)), (3, (3, 1, 2, 2, 1, 1)), (3, (4, 1, 2, 2, 1, 1)), (3, (2, 1, 2, 0, 1, 2)),
        (3, (6, 1, 1, 2, 0, 1)), (3, (7, 2, 1, 4, 0, 1)), (3, (8, 3, 1, 5, 0, 1)), (3, (2, 0, 2, 1, 1, 2)),
        (3, (4, 2, 2, 1, 1, 1)),
    ]
    allok = True
    for i, (dim, L) in enumerate(cases):
        for split, tg in ((None, "full"), ((1, 2), "splitA1B2"), ((3, 0), "splitA3"), ((0, 3), "splitB3")):
            try:
                allok &= check(dim, L, split, f"{i}{tg}", rng, force3=(split is not None and split[0] == 1))
            except RuntimeError as e:
                print(f"{i}{tg}: dim={dim} L={L} FAILED/rejected: {str(e).strip()[:200]}")
    print("ALL OK" if allok else "SOME FAILURES")
