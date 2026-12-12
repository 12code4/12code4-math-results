"""Acceptance tests for g7f_window.WindowBB (notes/g7-2026-11-claude.md §4).
  (a) brute force over all t mod Pi (h_cap by exact DP) on random small sets, n = 3..6;
  (b) J21's exhaustive max h on its 83 exhaustive survivors (results/g7_survivors_exact_jules.txt);
  (c) known extremal values: g(5) = 6 and g(6) = 8 examples reach 6 / 8, hub G1 reaches 9.
"""
import sys, os, re, time, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from g7f_window import WindowBB, vcap, demand
from n5_referee import h_exact, check_witness


def brute_max(A):
    W = WindowBB(A)
    M = W.M
    Pi = 1
    for p in W.primes:
        Pi *= p ** W.c[p]
    best = 0
    ps = W.primes
    for t in range(Pi):
        dp = {tuple(W.e[p] for p in ps): 0}
        for k in range(M):
            v = tuple(vcap((t + k) % (p ** W.c[p]), p, W.c[p]) for p in ps)
            if not any(v):
                continue
            upd = {}
            for st, cc in dp.items():
                ns = tuple(max(0, a - b) for a, b in zip(st, v))
                if ns != st and (ns not in dp or cc + 1 < dp[ns]) and (ns not in upd or cc + 1 < upd[ns]):
                    upd[ns] = cc + 1
            for kk, cc in upd.items():
                if kk not in dp or cc < dp[kk]:
                    dp[kk] = cc
        best = max(best, dp[tuple(0 for _ in ps)])
    return best, Pi


def test_a(ntests=60, seed=7):
    rng = random.Random(seed)
    bad = 0
    done = 0
    while done < ntests:
        n = rng.randint(3, 6)
        M = rng.randint(8, 40)
        A = sorted(set(rng.randint(2, M - 1) for _ in range(n - 1)) | {M})
        W = WindowBB(A)
        Pi = 1
        for p in W.primes:
            Pi *= p ** W.c[p]
        if Pi > 3000:
            continue
        b, _ = brute_max(A)
        m = W.max_hcap()
        done += 1
        if b != m:
            bad += 1
            print("MISMATCH", A, b, m)
    print(f"(a) brute force vs BB: {done} sets, mismatches {bad}")
    return bad == 0


def test_b():
    path = os.path.join(os.path.dirname(__file__), '..', 'results', 'g7_survivors_exact_jules.txt')
    rows = []
    for line in open(path):
        m = re.match(r'\s*(\d+) \| \(([\d, ]+)\)\s*\|\s*(\d+) \| (\w+)\s*\|\s*(\d+)', line)
        if m:
            A = tuple(int(x) for x in m.group(2).split(','))
            rows.append((int(m.group(1)), A, int(m.group(3)), m.group(4), int(m.group(5))))
    ex = [r for r in rows if r[3] == 'exhaustive']
    bad = 0
    t0 = time.time()
    for idx, A, Pi, meth, mh in ex:
        m = WindowBB(A).max_hcap(lo=5)
        if m != mh:
            bad += 1
            print("MISMATCH J21", idx, A, mh, m)
    print(f"(b) J21 exhaustive sets: {len(ex)}, mismatches {bad} [{time.time()-t0:.1f}s]")
    return bad == 0


def test_c():
    ok = True
    L, H = [23, 29, 31], [37, 41]
    F2p = sorted(a * b for a in L for b in H)
    cases = [("E3 (n=5, h=6)", [713, 943, 1073, 1147, 1189], 6),
             ("E1 (n=5, h=6)", [13, 26, 77, 91, 143], 6),
             ("F2' (n=6, h=8)", F2p, 8),
             ("F1 bowtie (n=6, h=8)", [61*67, 61*79, 67*79, 71*73, 71*79, 73*79], 8),
             ("G1 (n=7, h=9)", sorted(F2p + [41]), 9)]
    for name, A, want in cases:
        W = WindowBB(A)
        t0 = time.time()
        r = W.check(want - 1)
        assert r is not True, name
        _, t, mod = r
        lo = t if t > 0 else t + mod
        h, w = h_exact(A, lo)          # true (uncapped) h on that window, refereed solver
        assert check_witness(A, w, lo)
        r2 = W.check(want)             # and nothing above `want` (g(5)=6, g(6)=8; g(7) side: 9 found)
        print(f"(c) {name}: BB finds window with h_cap >= {want}; exact h there = {h}; "
              f"max h_cap <= {want}: {r2 is True} [{time.time()-t0:.1f}s, nodes {W.nodes}]")
        ok &= (h >= want) and (r2 is True or want == 9)
    return ok


if __name__ == "__main__":
    which = sys.argv[1:] or ['a', 'b', 'c']
    res = {}
    if 'a' in which: res['a'] = test_a()
    if 'c' in which: res['c'] = test_c()
    if 'b' in which: res['b'] = test_b()
    print("ALL OK" if all(res.values()) else f"FAIL {res}")
