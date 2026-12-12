"""Erdős #708, n = 5: the finite checks used in notes/n5-upper-opus.md.

Packability (Lemma W of notes/n4-theory-opus.md): G is packable at level (r, k)
if G | q_1..q_s * p_1..p_m, s + m <= k, q_i <= M/(r+i) (some order), p_j primes
with p_j^2 > M.  `pk` = n4_certify.packable (exact).

W+ (notes/n5-upper-opus.md §2): with blocked set R = {t}, a piece q may sit in
slot i iff floor(M/q) - [q | t] >= i.  `c1plus(A, M)` branches over every
valuation profile v_p(t) in [v_p(L), e_p] of the hub t (L | t) and checks a
W+ cover with 5 extra elements exists in every branch.

Modes (all x-independent, all exact):
  --t7   : the finite inputs of Theorem A (h <= 7):
           D1/D2 ranges for 12 <= M <= 2000; F(M)-logic for 30 <= M <= 149;
           direct K-conditions for 21 <= M <= 40; refined K-conditions
           (unmatched u has floor(M/u) <= nu) for 15 <= M <= 20;
           per-set certificates for 11 <= M <= 14 (prints the uncertified sets).
  --t6   : the finite inputs of the h <= 6 partial results (§4):
           (4,2) for M <= 2000; singular triples at (3,3) for M <= 120;
           the (2,2,0) profile for M <= 140; all K4-e configurations with
           atoms < 46 under W+; nu = 1 census (plain (1,5)) for M <= 90.
  --quick: smoke test (a few seconds).
Reference timing (owner's PC, 2026-10-14, Python 3.13): --t7 about 10 s,
--t6 about 15 s.  The official record should come from a cloud re-run.
"""
import itertools
import math
import os
import sys
import time
from functools import lru_cache

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from n4_certify import packable as _packable, factor  # noqa: E402


@lru_cache(maxsize=None)
def pk(G, M, r, k):
    return _packable(G, M, r, k)


def G(X):
    return math.prod(X) // math.lcm(*X)


def fac(n):
    d = {}
    for p in factor(n):
        d[p] = d.get(p, 0) + 1
    return d


# ---------------------------------------------------------------- W+ (nu = 1)
def wplus_pack(res, w, M, k):
    """res: p -> residual exponent; w: p -> v_p(t).  Pieces q need
    floor(M/q) - [q | t] >= slot index (sorted); primes p^2 > M are free units."""
    atoms = []
    for p, r in res.items():
        atoms += [p] * r
    atoms.sort(reverse=True)
    large = [p for p in atoms if p * p > M]
    small = [p for p in atoms if p * p <= M]
    for nb in range(len(large), -1, -1):
        rest = small + large[nb:]
        s = k - nb
        if s < 0:
            continue
        if not rest:
            return True
        if s == 0:
            continue
        bins = [{} for _ in range(s)]

        def val(b):
            q = 1
            for p, e in b.items():
                q *= p ** e
            return q

        def ok():
            cs = []
            for b in bins:
                if not b:
                    continue
                divides = all(w.get(p, 0) >= e for p, e in b.items())
                cs.append(M // val(b) - (1 if divides else 0))
            cs.sort()
            return all(cs[j] >= j + 1 for j in range(len(cs)))

        def rec(i):
            if i == len(rest):
                return ok()
            p = rest[i]
            seen = set()
            for b in bins:
                key = tuple(sorted(b.items()))
                if key in seen:
                    continue
                seen.add(key)
                b[p] = b.get(p, 0) + 1
                good = val(b) <= M and rec(i + 1)
                b[p] -= 1
                if b[p] == 0:
                    del b[p]
                if good:
                    return True
            return False

        if rec(0):
            return True
    return False


def c1plus(A, M, k=5):
    """Return the list of valuation branches of t in which no W+ cover exists."""
    e = {}
    for a in A:
        for p, x in fac(a).items():
            e[p] = e.get(p, 0) + x
    l = fac(math.lcm(*A))
    ps = sorted(e)
    bad = []
    for wv in itertools.product(*[range(l.get(p, 0), e[p] + 1) for p in ps]):
        w = dict(zip(ps, wv))
        res = {p: e[p] - w[p] for p in ps if e[p] > w[p]}
        if not wplus_pack(res, w, M, k):
            bad.append(w)
    return bad


# ---------------------------------------------------------------- --t7
def t7(Mmax_D=2000):
    t0 = time.time()
    # D1 / D2: every d <= M (resp. <= M/2) packable at (5, 2)
    last1 = last2 = None
    F = {}
    for M in range(12, Mmax_D + 1):
        f = [d for d in range(2, M + 1) if not pk(d, M, 5, 2)]
        F[M] = f
        if f:
            last1 = M
        if any(2 * d <= M for d in f):
            last2 = M
    print(f"[t7] D1 (all d<=M at (5,2)) last failing M in 12..{Mmax_D}: {last1}")
    print(f"[t7] D2 (all g<=M/2 at (5,2)) last failing M in 12..{Mmax_D}: {last2}")
    # F(M)-logic, 30 <= M <= 149
    badF = []
    for M in range(30, 150):
        f = F[M]
        assert all(2 * d > M for d in f), M
        if len(f) >= 4:
            for X in itertools.combinations(f, 4):
                if not pk(G(X), M, 2, 5):
                    badF.append(("K2b", M, X))
            for Y in itertools.combinations([d for d in f if d < M], 4):
                if not pk(G(Y + (M,)), M, 1, 6):
                    badF.append(("K1", M, Y + (M,)))
    print(f"[t7] F(M)-logic 30..149: failures {badF}")
    # direct K-conditions 21..40 (K2a, K2b, K1 only needed for M <= 29)
    bad = []
    for M in range(21, 41):
        for g in range(2, M // 2 + 1):
            if not pk(g, M, 4, 3):
                bad.append(("K4", M, g))
        for X in itertools.combinations(range(2, M + 1), 3):
            if not pk(G(X), M, 3, 4):
                bad.append(("K3a", M, X))
        for g1 in range(1, M // 2 + 1):
            for g2 in range(g1, M // 2 + 1):
                if not pk(g1 * g2, M, 3, 4):
                    bad.append(("K3b", M, (g1, g2)))
        if M <= 29:
            Gs = {G(X) for X in itertools.combinations(range(2, M + 1), 3)}
            for Gv in Gs:
                for g in range(1, M // 2 + 1):
                    if not pk(Gv * g, M, 2, 5):
                        bad.append(("K2a", M, (Gv, g)))
            for X in itertools.combinations(range(2, M + 1), 4):
                if not pk(G(X), M, 2, 5):
                    bad.append(("K2b", M, X))
            for Y in itertools.combinations(range(M // 2 + 1, M), 4):
                if not pk(G(Y + (M,)), M, 1, 6):
                    bad.append(("K1", M, Y + (M,)))
    print(f"[t7] direct K-conditions 21..40: failures {bad[:10]} (total {len(bad)})")
    # refined K-conditions 15..20
    bad = []
    for M in range(15, 21):
        rng = range(2, M + 1)

        def U(nu):
            return [u for u in rng if M // u <= nu]
        for a in rng:
            for u in U(4):
                if u != a and not pk(math.gcd(a, u), M, 4, 3):
                    bad.append(("K4", M, a, u))
        for a in rng:
            for u, v in itertools.combinations(U(3), 2):
                if a not in (u, v) and not pk(G((a, u, v)), M, 3, 4):
                    bad.append(("K3a", M, a, u, v))
        for u, v in itertools.combinations(U(3), 2):
            for a in rng:
                for b in rng:
                    if len({a, b, u, v}) == 4 and not pk(math.gcd(a, u) * math.gcd(b, v), M, 3, 4):
                        bad.append(("K3b", M, a, u, b, v))
        for us in itertools.combinations(U(2), 3):
            for a in rng:
                if a not in us and not pk(G((a,) + us), M, 2, 5):
                    bad.append(("K2b", M, a) + us)
        for us in itertools.permutations(U(2), 3):
            if us[0] > us[1]:
                continue
            for a in rng:
                for b in rng:
                    if len({a, b, *us}) == 5 and not pk(G((a, us[0], us[1])) * math.gcd(b, us[2]), M, 2, 5):
                        bad.append(("K2a", M, a, us, b))
        for Y in itertools.combinations(range(M // 2 + 1, M), 4):
            if not pk(G(Y + (M,)), M, 1, 6):
                bad.append(("K1", M, Y))
    print(f"[t7] refined K-conditions 15..20: failures {bad[:10]} (total {len(bad)})")
    # per-set certificates 11..14
    todo = []
    nsets = 0
    for M in range(11, 15):
        for Y in itertools.combinations(range(2, M), 4):
            A = Y + (M,)
            if sum(len(fac(a)) for a in A) <= 7:      # Cor. 2a: h <= sum omega(a)
                continue
            nsets += 1
            if not cert7(A, M):
                todo.append(A)
    print(f"[t7] 11<=M<=14: {nsets} sets with sum omega >= 8; uncertified {len(todo)}:")
    print("     ", todo)
    print(f"[t7] done in {time.time() - t0:.1f}s")


def cert7(A, M):
    for nu in range(1, 5):
        for matched in itertools.combinations(A, nu):
            un = [x for x in A if x not in matched]
            if any(M // u > nu for u in un):
                continue
            for assign in itertools.product(range(nu), repeat=len(un)):
                groups = [[m] for m in matched]
                for u, j in zip(un, assign):
                    groups[j].append(u)
                Gp = 1
                for g in groups:
                    if len(g) > 1:
                        Gp *= G(g)
                if not pk(Gp, M, nu, 7 - nu):
                    return False
    return True


# ---------------------------------------------------------------- --t6
def t6(Mmax_census=90):
    t0 = time.time()
    last = None
    for M in range(12, 2001):
        if any(not pk(g, M, 4, 2) for g in range(2, M // 2 + 1)):
            last = M
    print(f"[t6] nu=4: all g<=M/2 at (4,2): last failing M in 12..2000: {last}")
    fails = {}
    for M in range(12, 121):
        for X in itertools.combinations(range(M // 2 + 1, M + 1), 3):
            if not pk(G(X), M, 3, 3):
                fails.setdefault(M, []).append(X)
    print(f"[t6] singular triples at (3,3), 12<=M<=120: failures {fails}")
    f4 = {}
    for M in range(12, 141):
        H = range(M // 2 + 1, M + 1)
        gs = {}
        for a, b in itertools.combinations(H, 2):
            gs.setdefault(math.gcd(a, b), []).append((a, b))
        keys = sorted(gs)
        for i, g1 in enumerate(keys):
            for g2 in keys[i:]:
                if pk(g1 * g2, M, 3, 3):
                    continue
                if any(len({*p, *q}) == 4 for p in gs[g1] for q in gs[g2]):
                    f4.setdefault(M, []).append((g1, g2))
    print(f"[t6] profile (2,2,0) at (3,3), 12<=M<=140: failures {f4}")
    tested = plainfail = 0
    wfail = []
    minM = None
    for ga in range(2, 46):
        for de in range(ga + 1, 46):
            if math.gcd(ga, de) > 1:
                continue
            for al in range(2, 46):
                if math.gcd(al, ga) > 1 or math.gcd(al, de) > 1:
                    continue
                for be in range(al + 1, 46):
                    if math.gcd(be, ga) > 1 or math.gcd(be, de) > 1 or math.gcd(al, be) > 1:
                        continue
                    A = sorted({al * ga, al * de, be * ga, be * de, ga * de})
                    M = A[-1]
                    if len(A) < 5 or 2 * A[0] <= M:
                        continue
                    tested += 1
                    if not pk(G(A), M, 1, 5):
                        plainfail += 1
                        minM = M if minM is None else min(minM, M)
                        if c1plus(A, M):
                            wfail.append(A)
    print(f"[t6] K4-e configurations (atoms < 46): {tested}; plain (1,5) fails {plainfail} "
          f"(smallest M {minM}); W+ fails {wfail}")
    tot = pf = 0
    plusfail = []
    for M in range(12, Mmax_census + 1):
        for Y in itertools.combinations(range(M // 2 + 1, M), 4):
            A = Y + (M,)
            tot += 1
            if pk(G(A), M, 1, 5):
                continue
            pf += 1
            if c1plus(A, M):
                plusfail.append(A)
    print(f"[t6] nu=1 census 12<=M<={Mmax_census}: {tot} sets, plain (1,5) fails {pf}, W+ fails {plusfail}")
    print(f"[t6] done in {time.time() - t0:.1f}s")


def quick():
    print("E4b plain (1,5):", pk(G((247, 299, 323, 391, 437)), 437, 1, 5),
          " W+ bad branches:", c1plus((247, 299, 323, 391, 437), 437))
    print("D1 at M=150:", all(pk(d, 150, 5, 2) for d in range(2, 151)),
          " D1 at M=149 fails at:", [d for d in range(2, 150) if not pk(d, 149, 5, 2)])


if __name__ == "__main__":
    args = sys.argv[1:] or ["--quick"]
    if "--quick" in args:
        quick()
    if "--t7" in args:
        t7()
    if "--t6" in args:
        t6()
