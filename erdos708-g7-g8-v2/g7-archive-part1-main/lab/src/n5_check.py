"""Erdős #708, n = 5 (and the n = 6 lower bound): exact checker for notes/n5-opus.md.

    h(A, I) = min{ |B| : B ⊆ I, prod(A) | prod(B) },  I = {lo, ..., lo + max(A) - 1}.

Solver (independent of h_small.py / referee_check.py, though the idea is the same
as referee_check.h_dp): every t in I is replaced by its capped valuation vector
v(t) = (min(v_p(t), e_p))_p, e_p = v_p(prod A).  Elements are grouped by vector
(with multiplicity, truncated to the number of copies that can ever be useful)
and a 0/1 DP over residual-demand vectors gives the exact minimum over SETS B.
A witness B is reconstructed and re-checked with exact big-integer arithmetic.

Window construction for the hub examples: b0 = (product of the large primes) * k
with k fixed by CRT so that, for each hub prime p, the nearest multiple of
p^2 is as far from b0 as possible (b0/p ≡ (p-1)/2 mod p); I is the window of
length M containing b0 with left half-width `left` (default (M-1)//2).

Usage (each mode takes a few seconds on a laptop; cloud for anything bigger):
  python n5_check.py              # all explicit examples (n = 5: h = 6; n = 6: h = 8)
  python n5_check.py --small [N]  # exhaustive n = 5, max(A) <= N (default 9), all windows
  python n5_check.py --search     # randomized adversarial search for h >= 7 at n = 5
  python n5_check.py --model      # hub-model values for graphs with <= 8 edges
  python n5_check.py --packing    # Lemma-W packability facts for the n = 5 outlook
"""
import itertools
import random
import sys
import time
from math import prod


# ----------------------------------------------------------------------------
# arithmetic
# ----------------------------------------------------------------------------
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


def capped(t, ps, e):
    v = []
    for p in ps:
        c = 0
        while c < e[p] and t % p == 0:
            t //= p
            c += 1
        v.append(c)
    return tuple(v)


def crt(residues):
    """residues: list of (r, m) with pairwise coprime m; returns x mod prod(m)."""
    x, mod = 0, 1
    for r, m in residues:
        # solve x + mod*s ≡ r (mod m)
        s = ((r - x) * pow(mod, -1, m)) % m
        x += mod * s
        mod *= m
    return x % mod, mod


# ----------------------------------------------------------------------------
# exact solver
# ----------------------------------------------------------------------------
def h_exact(A, lo, want_witness=True):
    """Exact h(A, [lo, lo+M-1]); returns (h, B)."""
    M = max(A)
    e = demand(A)
    ps = sorted(e)
    start = tuple(e[p] for p in ps)
    zero = (0,) * len(ps)
    groups = {}
    for t in range(lo, lo + M):
        v = capped(t, ps, e)
        if any(v):
            groups.setdefault(v, []).append(t)
    # truncate multiplicities: more than max_p ceil(e_p / v_p) copies never help
    items = []
    for v, ts in groups.items():
        cap = max(-(-e[p] // v[i]) for i, p in enumerate(ps) if v[i])
        items.extend((v, t) for t in ts[:cap])
    # 0/1 DP: residual -> (count, back-pointer)
    dp = {start: (0, None)}
    for v, t in items:
        upd = {}
        for r, (c, link) in dp.items():
            r2 = tuple(a - b if a > b else 0 for a, b in zip(r, v))
            if r2 == r:
                continue
            cur = upd.get(r2) or dp.get(r2)
            if cur is None or cur[0] > c + 1:
                upd[r2] = (c + 1, (t, link))
        dp.update(upd)
    h, link = dp[zero]
    B = []
    while link is not None:
        t, link = link
        B.append(t)
    B.sort()
    assert len(B) == h and len(set(B)) == h
    assert all(lo <= b < lo + M for b in B)
    assert prod(B) % prod(A) == 0, "witness fails exact divisibility"
    return h, B


def multi_report(A, lo):
    """Elements of I divisible by >= 2 primes of A that exceed sqrt-ish size,
    or by p^2 for such a prime: the hand certificate of the hub argument."""
    M = max(A)
    e = demand(A)
    big = [p for p in sorted(e) if p * p * 64 > M]   # primes > sqrt(M)/8
    multi = []
    for t in range(lo, lo + M):
        d = [p for p in big if t % p == 0]
        sq = [p for p in big if e[p] >= 2 and t % (p * p) == 0]
        if len(d) >= 2 or sq:
            multi.append((t, d, sq))
    return multi


def hub_window(A, hubprimes, left=None, extra=()):
    """Window of length M around b0 = prod(hubprimes) * k, with b0/p ≡ (p-1)/2
    (mod p) for every hub prime p: the nearest multiples of p^2 are then at
    distances p(p-1)/2 and p(p+1)/2 from b0 (as far as possible).
    `extra` = list of (r, m) further congruences on k (m coprime to the hub)."""
    M = max(A)
    H = prod(hubprimes)
    cons = []
    for p in hubprimes:
        target = (p - 1) // 2
        # b0/p = (H/p) * k ≡ target (mod p)
        cons.append((target * pow(H // p, -1, p) % p, p))
    cons.extend(extra)
    k, _ = crt(cons)
    if k == 0:
        k = prod(m for _, m in cons)
    b0 = H * k
    if left is None:
        left = (M - 1) // 2
    return b0, b0 - left


# ----------------------------------------------------------------------------
# examples
# ----------------------------------------------------------------------------
def check(name, A, lo, expect):
    t0 = time.time()
    h, B = h_exact(A, lo)
    M = max(A)
    ok = "OK" if h == expect else "MISMATCH"
    print(f"[{ok}] {name}: n={len(A)}, A={sorted(A)}, M={M}, "
          f"I=[{lo},{lo + M - 1}], e={demand(A)}")
    print(f"       h = {h} (expected {expect}), witness B = {B}, "
          f"{time.time() - t0:.2f}s")
    assert h == expect
    return h


def examples():
    # E1: ErSu triangle (7,11,13) + {13, 26}; interval of the ErSu example.
    check("E1 triangle+13+26", [13, 26, 77, 91, 143], 5935, 6)
    # E2: Entry-1 hub {299,323,391,437} + the heavy prime 23 itself.
    check("E2 hub+23", [23, 299, 323, 391, 437], 96359, 6)
    # E3: pentagon C5 on 23,29,31,37,41 (cycle 23-41-29-37-31-23), all pair
    # products > M/2; hub window, no square conditions needed.
    A = [23 * 41, 41 * 29, 29 * 37, 37 * 31, 31 * 23]
    b0, lo = hub_window(A, [23, 29, 31, 37, 41])
    check("E3 pentagon C5", A, lo, 6)
    # E4: K4 - e on 31 < 37 < 41 < 43, missing edge 31*37; heavy 43, light 41
    # (41^2 < M = 41*43, so a multiple of 41^2 is unavoidable: h = 7 - 1 = 6).
    A = [31 * 41, 31 * 43, 37 * 41, 37 * 43, 41 * 43]
    b0, lo = hub_window(A, [31, 37, 41, 43])
    check("E4 K4-e", A, lo, 6)
    # E4b: smaller K4 - e on 13 < 17 < 19 < 23 (missing 13*17 = 221 > M/2):
    # P/L = 13*17*19^2*23^2 is NOT Lemma-W-packable at (1,5), yet h = 6.
    A = [13 * 19, 13 * 23, 17 * 19, 17 * 23, 19 * 23]
    b0, lo = hub_window(A, [13, 17, 19, 23])
    check("E4b K4-e small", A, lo, 6)
    # E5: triangle + two pendants at the heavy vertex: (61,67,79) + 79*71, 79*73
    A = [61 * 67, 61 * 79, 67 * 79, 71 * 79, 73 * 79]
    b0, lo = hub_window(A, [61, 67, 71, 73, 79])
    check("E5 triangle+2 pendants", A, lo, 6)
    # ---- n = 6 ----
    # F1: bowtie = triangles (61,67,79), (71,73,79) sharing the heavy 79.
    A = [61 * 67, 71 * 73, 61 * 79, 67 * 79, 71 * 79, 73 * 79]
    b0, lo = hub_window(A, [61, 67, 71, 73, 79])
    check("F1 bowtie (n=6)", A, lo, 8)
    for t, d, sq in multi_report(A, lo):
        print(f"       multi/square element {t}: primes {d}, squares {sq}")
    # F2: K_{2,3}: heavies 79, 83; lights 61, 67, 71.
    A = [p * q for p in (79, 83) for q in (61, 67, 71)]
    b0, lo = hub_window(A, [61, 67, 71, 79, 83])
    check("F2 K_{2,3} (n=6)", A, lo, 8)
    for t, d, sq in multi_report(A, lo):
        print(f"       multi/square element {t}: primes {d}, squares {sq}")
    # F2': smallest K_{2,3} found by the filtered scan (primes 5..79): heavies 37, 41.
    A = [p * q for p in (37, 41) for q in (23, 29, 31)]
    b0, lo = hub_window(A, [23, 29, 31, 37, 41])
    check("F2' K_{2,3} small (n=6)", A, lo, 8)
    # ---- n = 7, 8 (hub-model predictions 9 and 11) ----
    A = [p * q for p in (37, 41) for q in (23, 29, 31)] + [41]
    b0, lo = hub_window(A, [23, 29, 31, 37, 41])
    check("G1 K_{2,3} + 41 (n=7)", A, lo, 9)
    A = [p * q for p in (59, 61) for q in (37, 41, 43, 47)]
    b0, lo = hub_window(A, [37, 41, 43, 47, 59, 61])
    check("G2 K_{2,4} (n=8)", A, lo, 11)
    # F3: smallest-scale n=6 attempt: ErSu triangle (7,11,13) doubled at 13:
    # bowtie needs 4 lights in (sqrt(M/2), sqrt(M)), so use the K_{2,3} with
    # small primes when available (see notes); here the cheap singleton route:
    # {13, 26, 39, 77, 91, 143}: e_13 = 5 -> h = 1 + 1 + 1 + 4 = 7 = n + 1.
    check("F3 triangle+13,26,39 (n=6)", [13, 26, 39, 77, 91, 143], 5935, 7)


# ----------------------------------------------------------------------------
# exhaustive small range
# ----------------------------------------------------------------------------
def worst_all_windows(A):
    M = max(A)
    e = demand(A)
    ps = sorted(e)
    P = prod(p ** e[p] for p in ps)
    vecs = [capped(t, ps, e) for t in range(1, P + M + 1)]
    seen = {}
    best = (0, None)
    for lo in range(1, P + 1):
        key = tuple(sorted(v for v in vecs[lo - 1:lo - 1 + M] if any(v)))
        if key not in seen:
            seen[key] = h_exact(A, lo, want_witness=False)[0]
            if seen[key] > best[0]:
                best = (seen[key], lo)
    return best


def small(n=5, Mmax=10):
    t0 = time.time()
    overall = (0, None)
    for M in range(n + 1, Mmax + 1):
        mx = (0, None)
        for rest in itertools.combinations(range(2, M), n - 1):
            A = list(rest) + [M]
            h, lo = worst_all_windows(A)
            if h > mx[0]:
                mx = (h, (A, lo))
        print(f"  n={n}, max(A)={M}: max h = {mx[0]} at {mx[1]}")
        if mx[0] > overall[0]:
            overall = mx
    print(f"n={n}, max(A)<={Mmax}: max h = {overall[0]}  ({time.time() - t0:.1f}s)")


# ----------------------------------------------------------------------------
# structured search for h >= 7 at n = 5
# ----------------------------------------------------------------------------
def primes_in(a, b):
    return [p for p in range(max(2, a), b) if all(p % q for q in range(2, int(p ** .5) + 1))]


def _record(best, h, A, lo, tag):
    if h > best[0]:
        print(f"  [{tag}] new best h = {h}: A = {sorted(A)}, lo = {lo}")
        return (h, (sorted(A), lo))
    return best


def search(seconds=4.0, seed=1):
    """Two randomized adversarial searches for h >= 7 at n = 5 (evidence only).

    (H) hub family: 3-5 primes from 11..61, A = 5 distinct elements among the
        semiprimes pq (pq > M/2 not enforced), the primes p and 2p, 3p; windows
        around a hub b0 divisible by all (or a random subset) of the primes, with
        multiples of p^2 pushed away (b0/p = (p-1)/2 mod p), half-widths random.
    (C) collision family: random A in [2, M], 12 <= M <= 120, windows placed so
        that a random multiple of lcm(S) (S random subset of A, |S| >= 2) lies
        at a random position of I.
    """
    rng = random.Random(seed)
    best, count = (0, None), 0
    pool = primes_in(11, 62)
    t0 = time.time()
    while time.time() - t0 < seconds:
        V = rng.randint(3, 5)
        pr = sorted(rng.sample(pool, V))
        cand = {pr[i] * pr[j] for i in range(V) for j in range(i + 1, V)}
        cand |= {p * s for p in pr for s in (1, 2, 3)}
        A = rng.sample(sorted(cand), 5)
        M = max(A)
        hubp = sorted({p for p in pr if any(a % p == 0 for a in A)})
        if rng.random() < 0.3 and len(hubp) > 2:
            hubp = sorted(rng.sample(hubp, len(hubp) - 1))
        left = (M - 1) // 2 if rng.random() < 0.5 else rng.randint(0, M - 1)
        extra = [(rng.randrange(q), q) for q in (2, 3) if q not in hubp]
        _, lo = hub_window(A, hubp, left=left, extra=extra)
        if lo < 1:
            continue
        h, _ = h_exact(A, lo)
        count += 1
        best = _record(best, h, A, lo, "H")
    nH, bestH = count, best
    best = (0, None)
    t1 = time.time()
    while time.time() - t1 < seconds:
        M = rng.randint(12, 120)
        A = rng.sample(range(2, M), 4) + [M]
        S = rng.sample(A, rng.randint(2, 5))
        L = 1
        for a in S:
            L = L * a // __import__("math").gcd(L, a)
        t = L * rng.randint(1, 10 ** 6)
        lo = t - rng.randint(0, M - 1)
        if lo < 1:
            continue
        h, _ = h_exact(A, lo)
        count += 1
        best = _record(best, h, A, lo, "C")
    print(f"search: {nH} hub-family solves, best h = {bestH[0]} at {bestH[1]}")
    print(f"        {count - nH} collision-family solves, best h = {best[0]} at {best[1]}")
    print(f"        total {time.time() - t0:.1f}s")


# ----------------------------------------------------------------------------
# the "hub model" (notes/n5-opus.md §2): value of a prime graph
# ----------------------------------------------------------------------------
def model_value(n_vert, edges, heavy, loops=0):
    """h predicted by the hub model for A = the edges (semiprimes pq) of a simple
    graph on primes plus loops (elements p^2, light p only); heavy vertices
    (p^2 > M, multiples of p^2 avoidable) must be independent, light vertices
    have exactly one usable multiple of p^2 in I besides the hub b0, and
    v_p(b0) = 1 for all p.  Value = min(hub route, no-hub route) (Hub Lemma)."""
    deg = [0] * n_vert
    for a, b in edges:
        deg[a] += 1
        deg[b] += 1
    for p in range(n_vert):
        if loops >> p & 1:
            deg[p] += 2
    hub, nohub = 1, 0
    for p in range(n_vert):
        d = deg[p]
        if d == 0:
            continue
        if heavy >> p & 1:
            hub += d - 1
            nohub += d
        else:
            hub += d - 1 - (1 if d >= 3 else 0)
            nohub += d - (1 if d >= 2 else 0)
    return min(hub, nohub)


def model_table(nmax=8, vmax=6, with_loops=False):
    """kappa(m) = max over graphs with m elements (edges, plus loops on light
    vertices if with_loops) on <= vmax vertices and heavy independent sets of
    (model value - m).  The model then predicts h = n + max_{m <= n} kappa(m)
    (extra elements = singletons p, 2p, ... on a heavy prime, +1 each)."""
    t0 = time.time()
    pairs = list(itertools.combinations(range(vmax), 2))
    best = {}
    for m in range(1, nmax + 1):
        bm = (-99, None)
        for ne in range(0 if with_loops else m, m + 1):
            nl = m - ne
            for E in itertools.combinations(pairs, ne):
                used = sorted({v for e in E for v in e})
                if used != list(range(len(used))):
                    continue
                k = max(len(used), 1 if nl else 0)
                for H in range(1 << k):
                    if any((H >> a & 1) and (H >> b & 1) for a, b in E):
                        continue
                    lights = [p for p in range(k) if not H >> p & 1]
                    for Ls in itertools.combinations(lights, nl):
                        Lmask = sum(1 << p for p in Ls)
                        val = model_value(k, E, H, Lmask)
                        if val - m > bm[0]:
                            bm = (val - m, (E, bin(H), bin(Lmask)))
        best[m] = bm
    run = -99
    for m in range(1, nmax + 1):
        run = max(run, best[m][0])
        print(f"  m={m}: kappa={best[m][0]:+d} (e.g. edges {best[m][1][0]}, heavy {best[m][1][1]}, "
              f"loops {best[m][1][2]}); model h(n={m}) = {m + run}")
    print(f"model table (loops={with_loops}): {time.time() - t0:.1f}s")


# ----------------------------------------------------------------------------
# packability facts used in notes/n5-opus.md §3 (Lemma W of the n = 4 note)
# ----------------------------------------------------------------------------
def packing_facts(Ms=(20, 30, 40, 50, 60)):
    import math
    import os
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from n4_certify import packable, g3
    t0 = time.time()
    for A in ([13 * 19, 13 * 23, 17 * 19, 17 * 23, 19 * 23],
              [31 * 41, 31 * 43, 37 * 41, 37 * 43, 41 * 43]):
        G = prod(A) // math.lcm(*A)
        print(f"K4-e {A}: P/L = {factorize(G)}; W-packable at (1,5): "
              f"{packable(G, max(A), 1, 5)}, at (1,6): {packable(G, max(A), 1, 6)}")
    for M in (30, 80):
        bad = [t for t in itertools.combinations(range(2, M + 1), 3)
               if not packable(g3(*t), M, 3, 3)]
        print(f"unrestricted triples, M={M}: G(x,y,z) not packable at (3,3): {bad}")
    for M in Ms:
        lo = M // 2 + 1
        c4 = [g for g in range(2, M // 2 + 1) if not packable(g, M, 4, 2)]
        sing = [t for t in itertools.combinations(range(lo, M + 1), 3)
                if not packable(g3(*t), M, 3, 3)]
        mixed = [(d,) + pr for pr in itertools.combinations(range(lo, M + 1), 2)
                 for d in range(M // 3 + 1, M // 2 + 1) if not packable(g3(d, *pr), M, 3, 3)]
        c2 = {k: sum(1 for S in itertools.combinations(range(lo, M + 1), 4)
                     if not packable(prod(S) // math.lcm(*S), M, 2, k)) for k in (4, 5)}
        c1 = {k: sum(1 for S in itertools.combinations(range(lo, M), 4)
                     if not packable(prod(S) * M // math.lcm(*S, M), M, 1, k)) for k in (5, 6)}
        print(f"M={M}: failures C4(4,2)={len(c4)}, 3G-singular(3,3)={len(sing)}, "
              f"3G-mixed(3,3)={len(mixed)}, 4-sets(2,4)={c2[4]}, (2,5)={c2[5]}, "
              f"5-sets(1,5)={c1[5]}, (1,6)={c1[6]}   [{time.time() - t0:.1f}s]")


if __name__ == "__main__":
    t0 = time.time()
    if "--small" in sys.argv:
        small(5, int(sys.argv[sys.argv.index("--small") + 1]) if len(sys.argv) > 2 and sys.argv[-1].isdigit() else 9)
    elif "--search" in sys.argv:
        search()
    elif "--packing" in sys.argv:
        packing_facts()
    elif "--model" in sys.argv:
        model_table(8, 6, False)
        model_table(7, 6, True)
    else:
        examples()
    print("total seconds", round(time.time() - t0, 2))
