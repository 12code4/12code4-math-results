"""Independent referee solver for h(A, I) and the Hub Lemma (written from scratch).
h(A,I) = min |B|, B subset of I (consecutive M=max(A) integers), prod(A) | prod(B).
Exact method: 0/1 knapsack DP over residual demand vectors (capped valuations).
Usage: python n5_referee.py [--small N]
"""
import sys, time, itertools
from math import gcd

def factor(n):
    f = {}; d = 2
    while d * d <= n:
        while n % d == 0: f[d] = f.get(d, 0) + 1; n //= d
        d += 1
    if n > 1: f[n] = f.get(n, 0) + 1
    return f

def vp(n, p):
    k = 0
    while n % p == 0: n //= p; k += 1
    return k

def demand(A):
    e = {}
    for a in A:
        for p, k in factor(a).items(): e[p] = e.get(p, 0) + k
    return e

def h_exact(A, lo, want_witness=True):
    """returns (h, witness list) for window [lo, lo+max(A)-1]."""
    M = max(A); e = demand(A); primes = sorted(e)
    start = tuple(e[p] for p in primes)
    zero = tuple(0 for _ in primes)
    vecs = []
    for t in range(lo, lo + M):
        v = tuple(min(vp(t, p), e[p]) for p in primes)
        if any(v): vecs.append((t, v))
    return _dp(start, zero, vecs)

def _dp(start, zero, vecs):
    dp = {start: (0, ())}
    for t, v in vecs:
        upd = {}
        for st, (c, w) in dp.items():
            ns = tuple(r - x if r > x else 0 for r, x in zip(st, v))
            if ns == st: continue
            cur = dp.get(ns); u = upd.get(ns)
            if (cur is None or c + 1 < cur[0]) and (u is None or c + 1 < u[0]):
                upd[ns] = (c + 1, w + (t,))
        dp.update({k: x for k, x in upd.items() if k not in dp or x[0] < dp[k][0]})
    c, w = dp[zero]
    return c, list(w)

def check_witness(A, B, lo):
    M = max(A); assert len(set(B)) == len(B) and all(lo <= b < lo + M for b in B)
    P = 1; Q = 1
    for a in A: P *= a
    for b in B: Q *= b
    return Q % P == 0

def crt(pairs):
    x, m = 0, 1
    for r, n in pairs:
        # solve x + m*k = r mod n
        k = ((r - x) * pow(m, -1, n)) % n
        x += m * k; m *= n
    return x % m, m

def hub_window(A, P, heavy, lightres=1):
    """window centred at b0: b0 = p*c_p mod p^2, c=(p-1)/2 for heavy, lightres for light."""
    M = max(A)
    pairs = [(p * ((p - 1) // 2 if p in heavy else lightres) % (p * p), p * p) for p in P]
    b0, m = crt(pairs)
    while b0 < M: b0 += m
    lam = (M - 1) // 2; rho = M - 1 - lam
    return b0, b0 - lam, lam, rho

def hub_bound(A, P, b0, lo):
    """Check H1,H2 concretely on the window; best Hub-Lemma bound over admissible H."""
    M = max(A); I = range(lo, lo + M); e = demand(A)
    assert b0 in I
    for p in P: assert vp(b0, p) == 1, ("H2", p)
    for t in I:
        if t != b0: assert sum(t % p == 0 for p in P) <= 1, ("H1", t)
    adm = [p for p in P if all(t == b0 or t % (p * p) for t in I)]
    best = 0; bestH = None
    for r in range(len(adm) + 1):
        for H in itertools.combinations(adm, r):
            Hs = set(H)
            no = sum(e.get(p, 0) for p in H) + sum(1 for p in P if p not in Hs and e.get(p, 0) >= 1)
            yes = 1 + sum(max(e.get(p, 0) - 1, 0) for p in H) + sum(1 for p in P if p not in Hs and e.get(p, 0) >= 2)
            b = min(no, yes)
            if b > best: best, bestH = b, H
    return best, bestH, adm

def run_example(name, A, P, heavy, claimed, window=None):
    t0 = time.time()
    if window: b0, lo = window; lam = rho = None
    else: b0, lo, lam, rho = hub_window(A, P, heavy)
    lb, H, adm = hub_bound(A, P, b0, lo)
    h, w = h_exact(A, lo)
    ok = check_witness(A, w, lo)
    print(f"{name}: A={sorted(A)} I=[{lo},{lo+max(A)-1}] b0={b0} HubLB={lb} (H={H}, admissible={adm}) exact h={h} witness={sorted(w)} ok={ok} claimed={claimed} "
          f"{'CONFIRMED' if (lb == h == claimed and ok) else 'MISMATCH'} [{time.time()-t0:.2f}s]")

def semis(pairs): return [p * q for p, q in pairs]

def examples():
    run_example("E1", [13, 26, 77, 91, 143], [7, 11, 13], [13], 6, window=(6006, 5935))
    run_example("E1'", [13, 26, 77, 91, 143], [7, 11, 13], [13], 6)
    run_example("E2", [23, 299, 323, 391, 437], [13, 17, 19, 23], [23], 6)
    run_example("E3", [713, 943, 1073, 1147, 1189], [23, 29, 31, 37, 41], [37, 41], 6)
    run_example("E4b", [247, 299, 323, 391, 437], [13, 17, 19, 23], [23], 6)
    run_example("E4", [1271, 1333, 1517, 1591, 1763], [31, 37, 41, 43], [43], 6)
    run_example("E5", [4087, 4819, 5293, 5609, 5767], [61, 67, 71, 73, 79], [79], 6)
    L, Hh = [23, 29, 31], [37, 41]
    F2p = [a * b for a in L for b in Hh]
    run_example("F2'", F2p, L + Hh, Hh, 8)
    L2, H2 = [61, 67, 71], [79, 83]
    run_example("F2", [a * b for a in L2 for b in H2], L2 + H2, H2, 8)
    run_example("F1", [61*67, 61*79, 67*79, 71*73, 71*79, 73*79], [61, 67, 71, 73, 79], [79], 8)
    run_example("G1", F2p + [41], L + Hh, Hh, 9)
    L3, H3 = [37, 41, 43, 47], [59, 61]
    run_example("G2", [a * b for a in L3 for b in H3], L3 + H3, H3, 11)

def small(N):
    best = 0; arg = None; t0 = time.time(); cnt = 0
    for A in itertools.combinations(range(1, N + 1), 5):
        M = A[-1]; e = demand(A); primes = sorted(e)
        per = 1
        for p in primes: per *= p ** e[p]
        start = tuple(e[p] for p in primes); zero = tuple(0 for _ in primes)
        vec = {}
        keys = {}
        for s in range(1, per + 1):
            key = tuple(tuple(min(vp(t, p), e[p]) for p in primes) for t in range(s, s + M))
            key = tuple(sorted(v for v in key if any(v)))   # order irrelevant for h
            if key not in keys: keys[key] = s
        for key, s in keys.items():
            c, _ = _dp(start, zero, [(i, v) for i, v in enumerate(key)])
            cnt += 1
            if c > best: best, arg = c, (A, s)
    print(f"max(A)<={N}: max h = {best} at {arg}, windows solved {cnt}, {time.time()-t0:.1f}s")

if __name__ == "__main__":
    if len(sys.argv) > 2 and sys.argv[1] == "--small":
        small(int(sys.argv[2]))
    else:
        examples()
