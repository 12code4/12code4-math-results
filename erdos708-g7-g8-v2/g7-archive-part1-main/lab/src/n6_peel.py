r"""Erdős #708, n = 6: computations of notes/n6-rows-opus.md (g(6) <= 8 via peeling).

Peeling Lemma (note §1): if S is a subset of A \ {max A} and prod(S) is packable at
(g(6-|S|), 8 - g(6-|S|)), then h(A, I) <= 8 for every window I (g(5)=6, g(4)=5, g(3)=4 [lit.],
g(2)=2, g(1)=1).  Lemma W' (note §2): in Lemma W every prime may be used as an uncapped piece.

Flags (combine freely; --free switches every packability test to Lemma W'):
  --wtest            randomized brute-force test of Lemma W' (3000 cases)
  --ftable           F_6(M) = {d <= M : d not packable at (6,2)}, 7 <= M <= 400; plain W with two
                     independent deciders, or (with --free) the W' table
  --surv LO HI       6-sets with max(A) = M in [LO, HI] that no peel closes (M <= 22: all 6-sets;
                     M >= 23: only A \ {M} inside F_6(M), since one peel closes every other set)
  --cert LO HI       plain grouping certificate (Theorem A method) on the peel survivors
  --ge LO HI         plain grouping, then the Gallai-Edmonds structural certificate where it fails
  --exact a,b,..     exact max over all windows of h(A, I) for one set (referee DP)
  --exactsurv LO HI PERMAX   the same for the peel survivors with window period <= PERMAX
  --peeltest         random exact test of the Peeling Lemma inequality
  --g344 LO HI       Lemma 3G(4,4): the constructive case analysis of note §4 on all triples,
                     every output certified (product, caps); stops after --tcap S seconds (default 14)
  --g344r LO HI K    the same on K random triples per M
Reference runs (owner's PC, 2026-10-15, each <= 30 s) are listed in the note, §7.
"""
import itertools, math, sys, time
from functools import lru_cache
sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__)))
from n4_certify import packable

def isprime(n):
    if n < 2: return False
    i = 2
    while i * i <= n:
        if n % i == 0: return False
        i += 1
    return True

def divisors(n):
    ds = [1]
    m, p = n, 2
    while p * p <= m:
        if m % p == 0:
            e = 0
            while m % p == 0: m //= p; e += 1
            ds = [d * p ** k for d in ds for k in range(e + 1)]
        p += 1
    if m > 1: ds = [d * k for d in ds for k in (1, m)]
    return ds

@lru_cache(None)
def pk(G, M, r, k):
    """Independent slot-form decider (written from the definition, as in the Entry 16 referee):
    slot j = 1..k takes a divisor q > 1 of the remaining G with q*(r+j) <= M, or a prime q, q*q > M."""
    @lru_cache(None)
    def f(G, j):
        if G == 1: return True
        if j > k: return False
        cap = M // (r + j)
        for q in divisors(G):
            if q == 1: continue
            if q <= cap or (q * q > M and isprime(q)):
                if f(G // q, j + 1): return True
        return False
    return f(G, 1)

@lru_cache(None)
def pkf(G, M, r, k):
    """Lemma W' (primes free, note §1): slot j = 1..k takes a divisor q > 1 of the remaining G with
    q*(r+j) <= M, or ANY prime q (no cap)."""
    @lru_cache(None)
    def f(G, j):
        if G == 1: return True
        if j > k: return False
        cap = M // (r + j)
        for q in divisors(G):
            if q == 1: continue
            if q <= cap or isprime(q):
                if f(G // q, j + 1): return True
        return False
    return f(G, 1)

FREE = [False]     # set by --free: use Lemma W' throughout
TCAP = [14.0]      # seconds; --tcap S overrides (cloud runs)
def long_cap(): return 27.0 if TCAP[0] == 14.0 else TCAP[0]
PK = {}
def pack(G, M, r, k):
    if FREE[0]: return pkf(G, M, r, k)
    return pack_w(G, M, r, k)

def pack_w(G, M, r, k):
    """packable(G, M, r, k); n4_certify.packable for few prime factors, the (equivalent,
    cross-checked in --ftable) slot decider pk for products with many prime factors."""
    key = (G, M, r, k)
    if key not in PK:
        PK[key] = packable(G, M, r, k) if G <= 10 ** 4 else pk(G, M, r, k)
    return PK[key]

def F(M, r=6):
    return [d for d in range(2, M + 1) if not pack(d, M, r, 2)]

def ftable_free():
    t0 = time.time(); last = None; big = []; small = []
    for M in range(7, 401):
        f = [d for d in range(2, M + 1) if not pkf(d, M, 6, 2)]
        if f: last = M
        if len(f) >= 5: big.append(M)
        if any(2 * d <= M for d in f): small.append(M)
        if M in (7, 10, 15, 20, 22, 23, 25, 29, 30, 40, 50, 62, 63, 100, 125, 174, 175):
            print(f"  F'6({M}) = {f}")
    print(f"F'6 (primes free) 7..400: last M with F'6 nonempty {last}; |F'6| >= 5 exactly for M in "
          f"{big[0] if big else None}..{big[-1] if big else None} ({len(big)} values); "
          f"F'6 meets [2, M/2] for M in {small[:3]}..{small[-3:]} [{time.time()-t0:.1f}s]")

def ftable():
    t0 = time.time(); bad = 0; last = None; big = []
    for M in range(7, 401):
        f1 = F(M); f2 = [d for d in range(2, M + 1) if not pk(d, M, 6, 2)]
        if f1 != f2: bad += 1; print("DECIDER MISMATCH", M, f1, f2)
        if f1: last = M
        if len(f1) >= 5: big.append(M)
        if M in (23, 29, 30, 40, 50, 62, 63, 80, 100, 125, 150, 174, 175):
            print(f"  F6({M}) = {f1}  (<= M/2: {[d for d in f1 if 2 * d <= M]})")
    print(f"F6 table 7..400: decider mismatches {bad}; last M with F6 nonempty: {last}; "
          f"M with |F6| >= 5: {big[0]}..{big[-1]} ({len(big)} values); "
          f"max |F6| on 63..400: {max(len(F(M)) for M in range(63, 401))} [{time.time()-t0:.1f}s]")

USED = {}
GV = {5: 6, 4: 5, 3: 4, 2: 2, 1: 1}     # g(n) for the remaining set
def peel_ok(A, use_g3=True):
    """returns the first peel S (as a tuple) that closes A, or None."""
    M = max(A); rest = [a for a in A if a != M]
    for s in (1, 2, 3, 4, 5):
        if s == 3 and not use_g3: continue
        g = GV[6 - s]
        for S in itertools.combinations(rest, s):
            if pack(math.prod(S), M, g, 8 - g):
                USED[s] = USED.get(s, 0) + 1; return S
    return None

def surv(lo, hi):
    t0 = time.time()
    for M in range(lo, hi + 1):
        if M <= 22: pool = list(range(2, M))
        else: pool = [d for d in F(M) if d != M]
        n = 0; s1 = []; s2 = []
        for R in itertools.combinations(pool, 5):
            A = R + (M,); n += 1
            if M <= 22 and any(pack(x, M, 6, 2) for x in R): continue
            if peel_ok(A, use_g3=False) is None:
                s2.append(A)
                if peel_ok(A, use_g3=True) is None: s1.append(A)
        print(f"M={M}: |pool|={len(pool)} sets={n} survivors(no g3)={len(s2)} survivors(with g3)={len(s1)} "
              f"{s1[:6]}{' ...' if len(s1) > 6 else ''} [{time.time()-t0:.1f}s]", flush=True)

# ---- Lemma 3G(4,4), constructive proof of the note (§4) ----
def decomp(x, y, z):
    """G = g^2 u v w with u,v,w pairwise coprime, g v w | x, g u w | y, g u v | z."""
    g = math.gcd(x, math.gcd(y, z)); u = v = w = 1
    ps = set()
    for t in (x, y, z):
        while t > 1:
            q = least_prime(t); ps.add(q)
            while t % q == 0: t //= q
    for p in ps:
        ex = [0, 0, 0]
        for i, t in enumerate((x, y, z)):
            while t % p == 0: t //= p; ex[i] += 1
        s = sorted(ex)
        if s[1] > s[0]:
            i = ex.index(s[0]); f = p ** (s[1] - s[0])
            if i == 0: u *= f
            elif i == 1: v *= f
            else: w *= f
    return g, u, v, w

def least_prime(n):
    p = 2
    while p * p <= n:
        if n % p == 0: return p
        p += 1
    return n

def g344_pieces(x, y, z, M):
    """pieces (q's, large primes) per the case analysis; returns (qs, ps, case)."""
    g, a, b, c = decomp(x, y, z)
    # sort (u,v,w) together with the elements so that u <= v <= w
    trip = sorted([(a, 0), (b, 1), (c, 2)])
    u, v, w = trip[0][0], trip[1][0], trip[2][0]
    G = g * g * u * v * w
    if G <= M // 5: return [G], [], "one"
    if v >= 8: return [g * w, g * u, v], [], "A"
    if w >= 8:   # v <= 7 < w
        if w <= M // 5: return [w, g * u, g * v], [], "B1"
        K = [q for q in (g * u, g * v) if q > 1]
        if g * v == 1:          # G = w <= M/2: D2(5,2)-type split, at (4,4)
            return d2split(w, M) + ("B2",)
        if isprime(w): return K, [w], "B3"
        d = least_prime(w); e = w // d
        if d >= 3 or 5 * e <= M: return [e, d] + K, [], "B4"
        if isprime(e): return [2] + K, [e], "B5"
        d2 = least_prime(e); e2 = e // d2
        return [e2, 2 * d2] + K, [], "B6"
    # w <= 7
    if v >= 5: return [g * w, g * v, u], [], "C1"
    if w >= 6: return [g * u, g * v, w], [], "C2"
    cc = u * v * w
    if 7 * g > M:
        ks = sorted(t // g for t in (x, y, z)); Gp = G // (g * g)
        if ks[-1] == 6: return [g, g, Gp], [], "C3"
        if isprime(g): return [Gp], [g, g], "C4"
        d = least_prime(g); e = g // d
        if ks[-1] == 5: return [g, e, d, Gp], [], "C5"        # g <= M/5
        return [e, e, d * Gp, d], [], "C5'"                    # kmax <= 4: corrected (note §4.2)
    if cc <= 6: return [g, g, cc], [], "C6"
    table = {(1, 2, 5): (2, 1, 5), (1, 3, 4): (2, 2, 3), (1, 3, 5): (3, 1, 5), (1, 4, 5): (2, 2, 5),
             (2, 3, 5): (3, 2, 5), (3, 4, 5): (4, 3, 5)}
    a1, a2, k = table[(u, v, w)]
    return [a1 * g, a2 * g, k], [], "C7"

def d2split(wv, M):
    """g <= M/2 at (5,2)  [D2 proof, n5-upper §2]; returned as (qs, ps)."""
    if 6 * wv <= M: return [wv], []
    if isprime(wv): return [], [wv]
    d = least_prime(wv); e = wv // d
    if d >= 3: return [e, d], []
    if 6 * e <= M: return [e, 2], []
    if isprime(e): return [2], [e]
    d2 = least_prime(e); e2 = e // d2
    if d2 >= 3: return [2 * e2, d2], []
    return [e2, 4], []

def certify(G, qs, ps, M, r, k):
    if len(qs) + len(ps) > k: return False
    if any(p * p <= M or not isprime(p) for p in ps): return False
    if (math.prod(qs) * math.prod(ps)) % G: return False
    qs = sorted([q for q in qs if q > 1], reverse=True)
    return all(q * (r + i + 1) <= M for i, q in enumerate(qs))

def g344_random(lo, hi, per_M, seed=1, tcap=10):
    import random
    rnd = random.Random(seed); t0 = time.time(); bad = 0; n = 0
    for M in range(lo, hi + 1):
        for _ in range(per_M):
            x, y, z = rnd.sample(range(2, M + 1), 3)
            G = x * y * z // math.lcm(x, y, z); qs, ps, case = g344_pieces(x, y, z, M); n += 1
            if not certify(G, qs, ps, M, 4, 4): bad += 1; print("  FAIL", M, (x, y, z), case, qs, ps)
        if time.time() - t0 > (tcap if TCAP[0] == 14.0 else TCAP[0]): hi = M; break
    print(f"3G(4,4) constructive proof, random triples {lo} <= M <= {hi}: {n} triples, failures {bad} [{time.time()-t0:.1f}s]")

def g344(lo, hi, decider_too=False):
    t0 = time.time(); fails = []; cases = {}
    for M in range(lo, hi + 1):
        for x, y, z in itertools.combinations(range(2, M + 1), 3):
            G = x * y * z // math.lcm(x, y, z)
            qs, ps, case = g344_pieces(x, y, z, M)
            cases[case] = cases.get(case, 0) + 1
            if not certify(G, qs, ps, M, 4, 4):
                fails.append((M, x, y, z, case, qs, ps))
                if len(fails) <= 5: print("  FAIL", M, (x, y, z), case, qs, ps, flush=True)
        if time.time() - t0 > TCAP[0]: print(f"  stopped at M={M} (time cap)"); hi = M; break
    print(f"3G(4,4) constructive proof, {lo} <= M <= {hi}: failures {len(fails)}; cases {cases} "
          f"[{time.time()-t0:.1f}s]", flush=True)
    return fails

# ---- plain grouping certificate (Theorem A method, n5-upper §3.1) for a single set ----
def gfun(X):
    return math.prod(X) // math.lcm(*X)

def cert8(A, T=8):
    """True if for every nu and every grouping (unmatched u with floor(M/u) <= nu, each joined
    to a matched element) the residual prod G(X_j) is packable at (nu, T - nu).
    Returns (ok, first failing (nu, groups))."""
    M = max(A); n = len(A)
    for nu in range(1, n):
        for U in itertools.combinations(A, n - nu):
            if any(M // u > nu for u in U): continue
            Mt = [a for a in A if a not in U]
            for phi in itertools.product(range(nu), repeat=len(U)):
                groups = [[a] for a in Mt]
                for u, j in zip(U, phi): groups[j].append(u)
                G = math.prod(gfun(X) for X in groups if len(X) > 1)
                if not pack(G, M, nu, T - nu): return False, (nu, groups)
    return True, None

def cert_fail_nus(A, T=8):
    """the set of nu for which some plain grouping fails."""
    M = max(A); n = len(A); out = set()
    for nu in range(1, n):
        for U in itertools.combinations(A, n - nu):
            if nu in out: break
            if any(M // u > nu for u in U): continue
            Mt = [a for a in A if a not in U]
            for phi in itertools.product(range(nu), repeat=len(U)):
                groups = [[a] for a in Mt]
                for u, j in zip(U, phi): groups[j].append(u)
                G = math.prod(gfun(X) for X in groups if len(X) > 1)
                if not pack(G, M, nu, T - nu): out.add(nu); break
    return out

def surv_cert(lo, hi, show=4):
    t0 = time.time(); tot = 0; totbad = 0
    for M in range(lo, hi + 1):
        pool = list(range(2, M)) if M <= 22 else [d for d in F(M) if d != M]
        bad = []; n = 0
        for R in itertools.combinations(pool, 5):
            A = R + (M,)
            if any(pack(x, M, 6, 2) for x in R): continue
            if peel_ok(A, use_g3=False) is not None: continue
            n += 1
            ok, why = cert8(A)
            if not ok: bad.append((A, why))
        tot += n; totbad += len(bad)
        print(f"M={M}: peel-survivors {n}, grouping-certificate failures {len(bad)} {bad[:show]} [{time.time()-t0:.1f}s]", flush=True)
        if time.time() - t0 > long_cap(): print("  time cap; stopped at", M); break
    print("total survivors", tot, "cert failures", totbad)

# ---- Gallai-Edmonds structural certificate (x-independent) ----
def vpow(n, p):
    k = 0
    while n % p == 0: n //= p; k += 1
    return k

def primes_of(A):
    ps = set()
    for a in A:
        t = a
        while t > 1:
            q = least_prime(t); ps.add(q)
            while t % q == 0: t //= q
    return sorted(ps)

def has_saturating_matching(inc, D, m):
    """targets 0..m-1 each get a distinct mate x in D with t in inc[x]."""
    match = {}
    def aug(t, seen):
        for x in D:
            if t in inc[x] and x not in seen:
                seen.add(x)
                if x not in match or aug(match[x], seen):
                    match[x] = t; return True
        return False
    return all(aug(t, set()) for t in range(m))

def ge_cert(A, T=8, collect=False, nus=None):
    """For every GE structure (deficiency delta = |A| - nu, D, N(D) = {0..m-1}, incidences N(x) of the
    true sizes with N(x) subset N(D), x | y => N(y) subset N(x), the common divisors in D of two targets
    having lcm < M, a matching saturating N(D)), the residual
        prod_p p^{max(0, sum_{x in D} v_p(x) - sum_{t in N(D)} v_p(lcm D_t))}
    must be packable at (nu, T - nu).  Returns the failing structures (empty list = certified).
    Targets are unlabelled: new targets are always taken lowest-index first (symmetry breaking)."""
    M = max(A); n = len(A); ps = primes_of(A); fails = []
    for delta in range(1, n):
        nu = n - delta
        if nus is not None and nu not in nus: continue
        for m in range(1, nu + 1):
            if m + delta > n: break
            for D in itertools.combinations(sorted(A, reverse=True), m + delta):
                if any(M // x > m for x in D): continue
                sizes = [sorted({M // x, -(-M // x)} & set(range(1, m + 1))) for x in D]
                inc = {}
                def rec(i, used):
                    if fails and not collect: return
                    if i == len(D):
                        if used < m: return
                        Dt = [[x for x in D if t in inc[x]] for t in range(m)]
                        if not has_saturating_matching(inc, D, m): return
                        Q = 1
                        for p in ps:
                            r = sum(vpow(x, p) for x in D) - sum(vpow(math.lcm(*d), p) for d in Dt)
                            if r > 0: Q *= p ** r
                        if not pack(Q, M, nu, T - nu):
                            fails.append((nu, D, [sorted(d) for d in Dt], Q))
                        return
                    x = D[i]
                    for k in sizes[i]:
                        for old in range(0, min(k, used) + 1):
                            new = k - old
                            if used + new > m: continue
                            for oc in itertools.combinations(range(used), old):
                                S = frozenset(oc) | frozenset(range(used, used + new))
                                ok = True
                                for y in D[:i]:
                                    if (x % y == 0 and not S <= inc[y]) or (y % x == 0 and not inc[y] <= S):
                                        ok = False; break
                                    if len(S & inc[y]) >= 2 and math.lcm(x, y) >= M:
                                        ok = False; break
                                if not ok: continue
                                # triples and more: common divisors of two targets, lcm < M
                                for t1, t2 in itertools.combinations(sorted(S), 2):
                                    com = [y for y in D[:i] if t1 in inc[y] and t2 in inc[y]] + [x]
                                    if math.lcm(*com) >= M: ok = False; break
                                if not ok: continue
                                inc[x] = S
                                rec(i + 1, used + new)
                                del inc[x]
                rec(0, 0)
                if fails and not collect: return fails
    return fails

def surv_ge(lo, hi, show=3):
    t0 = time.time(); tot = totbad = 0; allbad = []
    for M in range(lo, hi + 1):
        pool = list(range(2, M)) if M <= 22 else [d for d in F(M) if d != M]
        n = 0; bad = []
        for R in itertools.combinations(pool, 5):
            A = R + (M,)
            if any(pack(x, M, 6, 2) for x in R): continue
            if peel_ok(A, use_g3=False) is not None: continue
            n += 1
            nus = cert_fail_nus(A)
            if not nus: continue
            f = ge_cert(A, nus=nus)
            if f: bad.append((A, f[0]))
        tot += n; totbad += len(bad); allbad += bad
        print(f"M={M}: peel-survivors {n}, GE-certificate failures {len(bad)} {bad[:show]} [{time.time()-t0:.1f}s]", flush=True)
        if time.time() - t0 > long_cap(): print("  time cap; stopped at", M); break
    print("total", tot, "GE failures", totbad, "| multi-peel sizes used (calls):", USED)
    return allbad

# ---- randomized test of Lemma W' (primes free) against brute force ----
def wtest(N=3000, seed=708):
    import random
    rnd = random.Random(seed); t0 = time.time(); tested = 0; bad = 0; tight = 0
    while tested < N and time.time() - t0 < 25:
        M = rnd.randint(8, 30); n = rnd.randint(3, 6)
        A = sorted(rnd.sample(range(2, M), n - 1) + [M])
        lo = rnd.randint(1, 10 ** 6); I = list(range(lo, lo + M))
        r = rnd.randint(0, 5); R = rnd.sample(I, r)
        P = math.prod(A); ps = primes_of(A)
        Q = 1
        for p in ps:
            rho = sum(vpow(a, p) for a in A) - sum(vpow(t, p) for t in R)
            if rho > 0: Q *= p ** rho
        k = next((k for k in range(0, 5) if pkf(Q, M, r, k)), None)
        if k is None: continue
        tested += 1
        if not pkf(Q, M, r, k - 1) if k > 0 else False: pass
        rest = [t for t in I if t not in R]; base = math.prod(R)
        ok = any(math.prod(E) * base % P == 0 for j in range(k + 1) for E in itertools.combinations(rest, j))
        if not ok:
            bad += 1; print("  W' VIOLATION", A, lo, R, Q, k)
        # how often does W' succeed where plain W (p^2 > M) fails at the same k?
        if k > 0 and not packable(Q, M, r, k): tight += 1
    print(f"W' test: {tested} random (A, I, R) with a W' packing; brute-force violations {bad}; "
          f"cases where plain W fails at the same k: {tight} [{time.time()-t0:.1f}s]")

# ---- exact max over all windows (independent check of individual sets) ----
def exact_max_h(A, tlimit=25):
    """max over all windows of h(A, I), exactly: valuations capped at c_p = min(e_p, L_p + 1),
    L_p = floor(log_p M); windows enumerated mod prod p^{c_p} (CRT; capping at L_p + 1 is the
    adversary's best choice by monotonicity).  Uses the referee DP n5_referee._dp (exact)."""
    from n5_referee import _dp, check_witness
    M = max(A); ps = primes_of(A)
    e = {p: sum(vpow(a, p) for a in A) for p in ps}
    cap = {}
    for p in ps:
        L = 0
        while p ** (L + 1) <= M: L += 1
        cap[p] = min(e[p], L + 1)
    per = math.prod(p ** cap[p] for p in ps)
    start = tuple(e[p] for p in ps); zero = tuple(0 for _ in ps)
    vec = lambda t: tuple(min(vpow(t, p), cap[p]) for p in ps)
    seen = {}; best = (0, None); t0 = time.time()
    V = [vec(t) for t in range(1, per + M + 1)]
    for x in range(per):
        key = tuple(sorted(v for v in V[x:x + M] if any(v)))
        if key in seen: continue
        c, w = _dp(start, zero, [(i, v) for i, v in enumerate(key)])
        seen[key] = c
        if c > best[0]: best = (c, x)
        if time.time() - t0 > tlimit: return None, per, len(seen)
    return best, per, len(seen)

def peeltest(N=400, seed=7, tcap=10):
    """random sanity test of the Peeling Lemma: for random 6-sets and windows, exact
    h(A, I) <= h(A minus x, I) + k(x), k(x) = least k with x W'-packable at (h(A minus x, I), k)."""
    import random
    from n5_referee import h_exact
    rnd = random.Random(seed); t0 = time.time(); n = bad = 0; hist = {}
    while n < N and time.time() - t0 < tcap:
        M = rnd.randint(20, 200); A = sorted(rnd.sample(range(2, M), 5) + [M])
        lo = rnd.randint(1, 10 ** 9); h, _ = h_exact(A, lo)
        x = rnd.choice(A[:-1]); B = [a for a in A if a != x]; h5, _ = h_exact(B, lo)
        k = next(k for k in range(0, 8) if pkf(x, M, h5, k))
        n += 1; hist[h] = hist.get(h, 0) + 1
        if h > h5 + k: bad += 1; print("  PEEL VIOLATION", A, lo, x, h, h5, k)
    print(f"peel test: {n} random (A, I, x), violations {bad}, distribution of exact h {dict(sorted(hist.items()))} [{time.time()-t0:.1f}s]")

if __name__ == "__main__":
    a = sys.argv
    if "--free" in a: FREE[0] = True
    if "--tcap" in a: TCAP[0] = float(a[a.index("--tcap") + 1])
    if "--wtest" in a: wtest()
    if "--peeltest" in a: peeltest()
    if "--exactsurv" in a:
        i = a.index("--exactsurv"); lo, hi, permax = int(a[i + 1]), int(a[i + 2]), int(a[i + 3])
        t0 = time.time(); res = []
        for M in range(lo, hi + 1):
            pool = [d for d in range(2, M) if not pack(d, M, 6, 2)]
            for R in itertools.combinations(pool, 5):
                A = R + (M,)
                if peel_ok(A, use_g3=False) is not None: continue
                ps = primes_of(A); e = {p: sum(vpow(x, p) for x in A) for p in ps}
                per = 1
                for p in ps:
                    L = 0
                    while p ** (L + 1) <= M: L += 1
                    per *= p ** min(e[p], L + 1)
                if per > permax: res.append((A, "skip", per)); continue
                b, per, nk = exact_max_h(A, tlimit=max(1, long_cap() - (time.time() - t0)))
                res.append((A, b[0] if b else None, per))
                if time.time() - t0 > long_cap(): break
        print("exact max h of peel survivors:", res, f"[{time.time()-t0:.1f}s]")
    if "--exact" in a:
        i = a.index("--exact"); A = tuple(int(v) for v in a[i + 1].split(","))
        t0 = time.time(); print("exact max h", A, exact_max_h(A), f"[{time.time()-t0:.1f}s]")
    if "--ftable" in a: ftable_free() if FREE[0] else ftable()
    if "--surv" in a: i = a.index("--surv"); surv(int(a[i + 1]), int(a[i + 2]))
    if "--cert" in a: i = a.index("--cert"); surv_cert(int(a[i + 1]), int(a[i + 2]))
    if "--ge" in a: i = a.index("--ge"); surv_ge(int(a[i + 1]), int(a[i + 2]))
    if "--g344" in a: i = a.index("--g344"); g344(int(a[i + 1]), int(a[i + 2]))
    if "--g344r" in a: i = a.index("--g344r"); g344_random(int(a[i + 1]), int(a[i + 2]), int(a[i + 3]))
