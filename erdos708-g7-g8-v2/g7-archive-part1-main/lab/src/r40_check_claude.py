#!/usr/bin/env python3
"""r40_check_claude.py -- referee R40 of Entry 182 (Corollary ZI4, peels with |T| >= 4), Claude Opus 5.5 agent, 2026-11-27.

Written from the definitions (Entry 0 sec. 1; Lemma W'; Peeling Lemma, general form, R38 sec. 2.1).  It does NOT import
src/r38_check_claude.py or src/lane2_peel4_check_claude.py, and shares no code with the C enumerator.  numpy + stdlib.

  h(S, I)  = min |B|, B subset of the window I = {x+1, ..., x+L}, prod S | prod B.
             Computed for ALL subsets S of A at once: one dense 0/1 DP over the box prod_p [0, e_p(A)] of capped
             valuation vectors (numpy, saturating shifts axis by axis), then a superset-minimum transform;
             h(S) = value at the need vector of S.  Cross-checked against plain subset enumeration (mode hcmp).
  kappa_L(G; h) = least s + m with G | q_1..q_s p_1..p_m, q_i composite, q_(1) >= q_(2) >= ..., q_(i) <= L/(h+i),
             p_j primes.  kap_div: q restricted to divisors of what is left of G; kap_lit: q any composite <= cap
             (literal definition).  Cross-checked (mode kcmp).
  H_F(A)   = ZI subset DP: base g(|S|) (g(1..6) = 1, 2, 4, 5, 6, 8), ZK steps x -> x + max(1, kappa(r_S(a); x)),
             peels x -> x + kappa(prod T; x) for |T| in F (T a proper subset, or T = S from H(empty) = 0 if 'all').

Rows checked on every subset S of A, every T subset of S with |T| >= 4, on every window (exact h):
  P4, P5, P6, P7 : h(S) <= h(S\\T) + kappa_L(prod T; h(S\\T))          (T proper)
  PS             : h(S) <= kappa_L(prod S; 0)                          (T = S)
  controls (must fail somewhere):
  C1 : kappa evaluated at h(S\\T) - 1          (caps one level too generous)
  C2 : kappa with caps of a window of length L+1 used on the length-L window
  C3 : kappa - 1
  C4 : the 'shared part' strengthening: prod T replaced by its part shared with S\\T, cost max(1, kappa) (a ZK-like
       statement for |T| >= 4, T proper; NOT what Corollary ZI4 or the C code uses)
  and the DP: ZI4 (peels 2..4), ZI4nob (no base bounds), ZIall (peels of every size, T = S allowed), ZI3 (peels 2..3)
  against exact h(A).

Modes:
  brute SEED NSETS LLO LHI NWIN NLO NHI STYLE   STYLE: mix | smooth (primes <= 7, high multiplicity) | fewp (<= 3 primes)
                                               | top / topfew (survivor-like: max A = L, rest in [L/3, L), small primes)
  exh LMIN LMAX NLO NHI XMAX                   every A with max A = L, NLO <= |A| <= NHI, offsets 0 <= x < XMAX
  real FILE NWIN SEED                          the 26 survivors (lines '(a1, ..., a7) ...'): exact h on NWIN windows of
                                               length M = max A, the root 4-peel witness, and my own H4 witness search
  kcmp SEED N / hcmp SEED N                    cross-checks of kap_div vs kap_lit and of exact h vs enumeration
"""
import sys, itertools, random, time
from functools import lru_cache
from collections import Counter
import numpy as np

INF = 10 ** 4
GB = {1: 1, 2: 2, 3: 4, 4: 5, 5: 6, 6: 8}


def fac(n):
    f, d = {}, 2
    while d * d <= n:
        while n % d == 0:
            f[d] = f.get(d, 0) + 1
            n //= d
        d += 1 if d == 2 else 2
    if n > 1:
        f[n] = f.get(n, 0) + 1
    return f


def isprime(n):
    return n >= 2 and fac(n) == {n: 1}


def mul(fs):
    out = {}
    for f in fs:
        for p, e in f.items():
            out[p] = out.get(p, 0) + e
    return out


def key(f):
    return tuple(sorted(f.items()))


def vp(n, p):
    e = 0
    while n % p == 0:
        n //= p
        e += 1
    return e


# ---------------- kappa ----------------
@lru_cache(maxsize=None)
def kap_div(G, h, L):
    """G: tuple of (p, e).  Divisor pieces."""
    ps = tuple(p for p, _ in G)
    e0 = tuple(e for _, e in G)

    @lru_cache(maxsize=None)
    def f(rem, i, prev):
        best = sum(rem)
        cap = min(L // (h + i), prev)
        if cap < 4 or best <= 1:
            return best
        # divisors d <= cap of rem with Omega(d) >= 2
        divs = [(1, 0, ())]
        for j, p in enumerate(ps):
            nd = []
            for d, om, ex in divs:
                pw = 1
                for t in range(rem[j] + 1):
                    if d * pw > cap:
                        break
                    nd.append((d * pw, om + t, ex + (t,)))
                    pw *= p
            divs = nd
        for d, om, ex in divs:
            if om < 2:
                continue
            c = 1 + f(tuple(rem[j] - ex[j] for j in range(len(rem))), i + 1, d)
            if c < best:
                best = c
        return best
    return f(e0, 1, 10 ** 18)


def kap_lit(G, h, L):
    ps = [p for p, _ in G]
    e0 = tuple(e for _, e in G)
    comps = [q for q in range(4, L + 1) if not isprime(q)]
    memo = {}

    def f(rem, i, prev):
        k = (rem, i, prev)
        if k in memo:
            return memo[k]
        best = sum(rem)
        cap = min(L // (h + i), prev)
        if best > 1:
            for q in comps:
                if q > cap:
                    break
                nr = tuple(max(0, rem[j] - vp(q, ps[j])) for j in range(len(ps)))
                if nr == rem:
                    continue
                c = 1 + f(nr, i + 1, q)
                if c < best:
                    best = c
        memo[k] = best
        return best
    return f(e0, 1, 10 ** 18)


def kap(f, h, L):
    if not f:
        return 0
    return kap_div(key(f), max(h, 0), L)


# ---------------- exact h for all subsets ----------------
def sat_shift(arr, v, caps):
    out = arr
    for ax, (s, c) in enumerate(zip(v, caps)):
        if s == 0:
            continue
        sh = np.full_like(out, INF)
        src = [slice(None)] * out.ndim
        dst = [slice(None)] * out.ndim
        if s <= c:
            src[ax] = slice(0, c - s + 1)
            dst[ax] = slice(s, c + 1)
            sh[tuple(dst)] = out[tuple(src)]
        # everything at source index >= c - s + 1 saturates to c
        lo = max(0, c - s + 1)
        if lo <= c:
            src2 = [slice(None)] * out.ndim
            src2[ax] = slice(lo, c + 1)
            m = out[tuple(src2)].min(axis=ax, keepdims=True)
            dst2 = [slice(None)] * out.ndim
            dst2[ax] = slice(c, c + 1)
            sh[tuple(dst2)] = np.minimum(sh[tuple(dst2)], m)
        out = sh
    return out


def all_h(A, x, L):
    """dict mask -> h(S_mask, I) for I = {x+1..x+L}."""
    n = len(A)
    PA = mul([fac(a) for a in A])
    ps = sorted(PA)
    caps = [PA[p] for p in ps]
    dist = np.full([c + 1 for c in caps], INF, dtype=np.int32)
    dist[tuple(0 for _ in caps)] = 0
    for t in range(x + 1, x + L + 1):
        v = [min(vp(t, p), c) for p, c in zip(ps, caps)]
        if not any(v):
            continue
        dist = np.minimum(dist, sat_shift(dist, v, caps) + 1)
    g = dist
    for ax in range(g.ndim):
        g = np.flip(np.minimum.accumulate(np.flip(g, ax), axis=ax), ax)
    fa = [fac(a) for a in A]
    out = {}
    for mask in range(1 << n):
        need = mul([fa[i] for i in range(n) if mask >> i & 1])
        out[mask] = int(g[tuple(need.get(p, 0) for p in ps)])
    return out


def h_enum(S, x, L):
    P = 1
    for a in S:
        P *= a
    I = range(x + 1, x + L + 1)
    for k in range(L + 1):
        for B in itertools.combinations(I, k):
            pr = 1
            for b in B:
                pr *= b
            if pr % P == 0:
                return k


# ---------------- ZI DP ----------------
def zi(A, L, peels=(2, 3, 4), allpeel=False, base=True, zk=True):
    n = len(A)
    fa = [fac(a) for a in A]
    H = {0: 0}
    for mask in range(1, 1 << n):
        idx = [i for i in range(n) if mask >> i & 1]
        m = len(idx)
        best = GB[m] if (base and m in GB) else INF
        if zk:
            for i in idx:
                rest = mask & ~(1 << i)
                r = {p: e for p, e in fa[i].items() if any(A[j] % p == 0 for j in idx if j != i)}
                best = min(best, H[rest] + max(1, kap(r, H[rest], L)))
        sizes = range(2, m + 1) if allpeel else [t for t in peels if t < m]
        for t in sizes:
            for T in itertools.combinations(idx, t):
                rest = mask
                for i in T:
                    rest &= ~(1 << i)
                best = min(best, H[rest] + kap(mul([fa[i] for i in T]), H[rest], L))
        H[mask] = best
    return H


# ---------------- brute rows ----------------
def check(A, L, wins, st, show=3):
    n = len(A)
    fa = [fac(a) for a in A]
    full = (1 << n) - 1
    D = {
        'ZI4': zi(A, L)[full], 'ZI4nob': zi(A, L, base=False)[full],
        'ZIall': zi(A, L, allpeel=True)[full], 'ZI3': zi(A, L, peels=(2, 3))[full]}
    if D['ZI4'] < D['ZI3']:
        st['ZI4_better_than_ZI3'] += 1
    for x in wins:
        h = all_h(A, x, L)
        st['windows'] += 1
        for mask in range(1, full + 1):
            idx = [i for i in range(n) if mask >> i & 1]
            m = len(idx)
            for t in range(4, m + 1):
                for T in itertools.combinations(idx, t):
                    rest = mask
                    for i in T:
                        rest &= ~(1 << i)
                    G = mul([fa[i] for i in T])
                    hr = h[rest]
                    k = kap(G, hr, L)
                    row = 'PS' if t == m else 'P%d' % t
                    st[row] += 1
                    if L > max(A[i] for i in idx):
                        st[row + '_Lbig'] += 1
                    if h[mask] > hr + k:
                        st[row + '_VIOL'] += 1
                        if st[row + '_VIOL'] <= show:
                            print('VIOLATION', row, A, L, x, [A[i] for i in idx], [A[i] for i in T], h[mask], hr, k)
                    elif h[mask] == hr + k:
                        st[row + '_tight'] += 1
                    # controls
                    if hr >= 1 and h[mask] > hr + kap(G, hr - 1, L):
                        st['C1_fail'] += 1
                    if h[mask] > hr + kap(G, hr, L + 1):
                        st['C2_fail'] += 1
                    if h[mask] > hr + k - 1:
                        st['C3_fail'] += 1
                    sh = {p: e for p, e in G.items() if any(A[j] % p == 0 for j in idx if j not in T)}
                    if t < m and h[mask] > hr + max(1, kap(sh, hr, L)):
                        st['C4_fail'] += 1
                        if st['C4_fail'] <= 2:
                            print('C4 control fails (as expected):', A, L, x, [A[i] for i in idx], [A[i] for i in T],
                                  h[mask], hr, kap(sh, hr, L))
        for nm, HH in D.items():
            st[nm] += 1
            if h[full] > HH:
                st[nm + '_VIOL'] += 1
                print('ZI VIOLATION', nm, A, L, x, h[full], HH)
            elif h[full] == HH:
                st[nm + '_tight'] += 1


def gen_set(rng, Lmax, n, style):
    pool = list(range(2, Lmax + 1))
    if style in ('top', 'topfew'):
        # survivor-like: max A = Lmax, the other elements in [Lmax/3, Lmax), few small primes, high multiplicity
        lim = 13 if style == 'top' else rng.choice([5, 7])
        prs = [p for p in (2, 3, 5, 7, 11, 13) if p <= lim]
        sm = [a for a in range(max(2, Lmax // 3), Lmax) if set(fac(a)) <= set(prs) or
              (style == 'top' and len(fac(a)) >= 2 and min(fac(a)) <= 3)]
        if len(sm) < n - 1:
            sm = list(range(max(2, Lmax // 3), Lmax))
        return tuple(sorted(rng.sample(sm, n - 1) + [Lmax]))
    if style == 'smooth' or (style == 'mix' and rng.random() < 0.4):
        sm = [a for a in pool if max(fac(a)) <= 7]
        if len(sm) >= n:
            pool = sm
    elif style == 'fewp' or (style == 'mix' and rng.random() < 0.5):
        k = rng.randint(2, 3)
        prs = rng.sample([2, 3, 5, 7, 11, 13], k)
        sm = [a for a in pool if set(fac(a)) <= set(prs)]
        if len(sm) >= n:
            pool = sm
    A = rng.sample(pool, n)
    if rng.random() < 0.7 and Lmax not in A and (style == 'mix'):
        A[rng.randrange(n)] = Lmax
        A = list(set(A))
    return tuple(sorted(A))


def adv_x(rng, A, L):
    PA = mul([fac(a) for a in A])
    p = rng.choice(sorted(PA))
    q = p ** rng.randint(1, PA[p] + 2)
    base = rng.randrange(1, 10 ** 7) * q
    c = rng.randrange(4)
    x = [base, base - L, base - L - 1, base - rng.randrange(L)][c]
    return max(0, x)


def mode_brute(seed, nsets, llo, lhi, nwin, nlo, nhi, style):
    rng = random.Random(seed)
    st = Counter()
    t0 = time.time()
    for _ in range(nsets):
        L = rng.randint(llo, lhi)
        n = rng.randint(nlo, nhi)
        Lmax = L if rng.random() < 0.7 else rng.randint(max(n + 2, L // 2), L)
        A = gen_set(rng, Lmax, n, style)
        if len(A) < 4:
            continue
        PA = mul([fac(a) for a in A])
        box = 1
        for e in PA.values():
            box *= e + 1
        if box > 40000:
            st['skipped_box'] += 1
            continue
        wins = [rng.randrange(10 ** 12) if w % 2 == 0 else adv_x(rng, A, L) for w in range(nwin)]
        check(A, L, wins, st)
        st['sets'] += 1
    print('BRUTE seed %d nsets %d L %d-%d nwin %d n %d-%d style %s (%.0f s):' % (
        seed, nsets, llo, lhi, nwin, nlo, nhi, style, time.time() - t0),
        ' '.join('%s=%d' % kv for kv in sorted(st.items())), flush=True)


def mode_exh(lmin, lmax, nlo, nhi, xmax):
    st = Counter()
    t0 = time.time()
    for L in range(lmin, lmax + 1):
        for n in range(nlo, nhi + 1):
            for rest in itertools.combinations(range(2, L), n - 1):
                A = rest + (L,)
                P = 1
                for p, e in mul([fac(a) for a in A]).items():
                    P *= p ** e
                check(A, L, list(range(min(xmax, P))), st, show=3)
                st['sets'] += 1
    print('EXH L %d-%d n %d-%d x<%d (%.0f s):' % (lmin, lmax, nlo, nhi, xmax, time.time() - t0),
          ' '.join('%s=%d' % kv for kv in sorted(st.items())), flush=True)


def mode_kcmp(seed, N):
    rng = random.Random(seed)
    bad = 0
    for _ in range(N):
        L = rng.randint(8, 48)
        h = rng.randint(0, 7)
        x = 1
        for _ in range(rng.randint(2, 7)):
            x *= rng.choice([2, 2, 2, 3, 3, 5, 7, 11])
        G = key(fac(x))
        a, b = kap_div(G, h, L), kap_lit(G, h, L)
        if a != b:
            bad += 1
            print('KCMP MISMATCH', x, h, L, a, b)
    print('KCMP seed %d N %d mismatches %d' % (seed, N, bad), flush=True)


def mode_hcmp(seed, N):
    rng = random.Random(seed)
    bad = 0
    for _ in range(N):
        n = rng.randint(1, 4)
        L = rng.randint(max(4, n + 1), 11)
        A = tuple(sorted(rng.sample(range(2, L + 1), n)))
        x = rng.choice([rng.randrange(5000), adv_x(rng, A, L)])
        h = all_h(A, x, L)
        for mask in range(1, 1 << n):
            S = [A[i] for i in range(n) if mask >> i & 1]
            if h[mask] != h_enum(S, x, L):
                bad += 1
                print('HCMP MISMATCH', A, S, x, L, h[mask], h_enum(S, x, L))
    print('HCMP seed %d N %d mismatches %d' % (seed, N, bad), flush=True)


def mode_real(fname, nwin, seed, tlimit=None):
    """The 26 survivors at their real size (L = M = max A)."""
    rng = random.Random(seed)
    sets = []
    for line in open(fname):
        if line.startswith('('):
            sets.append(tuple(int(t) for t in line[1:line.index(')')].split(',')))
    tot = Counter()
    t0 = time.time()
    for A in sets:
        L = max(A)
        n = 7
        fa = [fac(a) for a in A]
        # (a) my own witness: the best root 4-peel using my own H for the 3-element rest (DP with peels <= 3)
        best = None
        for T in itertools.combinations(range(n), 4):
            rest = tuple(A[i] for i in range(n) if i not in T)
            hr = zi(rest, L, peels=(2,))[7]
            k = kap(mul([fa[i] for i in T]), hr, L)
            if best is None or hr + k < best[0]:
                best = (hr + k, tuple(A[i] for i in T), hr, k)
        H3 = zi(A, L, peels=(2, 3))[127]
        # (b) exact h on windows (random and adversarial), and the 4-peel row for the witness
        Tm = sum(1 << A.index(a) for a in best[1])
        rest = 127 & ~Tm
        hs = []
        for w in range(nwin):
            x = rng.randrange(10 ** 15) if w % 2 == 0 else adv_x(rng, A, L)
            h = all_h(A, x, L)
            k = kap(mul([fa[i] for i in range(n) if Tm >> i & 1]), h[rest], L)
            hs.append((h[127], h[rest], k))
            tot['windows'] += 1
            if h[127] > 9:
                tot['h_gt_9'] += 1
            if h[127] > h[rest] + k:
                tot['peel_VIOL'] += 1
            if h[127] > best[0]:
                tot['H4_VIOL'] += 1
        print('REAL', A, 'H3', H3, 'root4peel', best, 'exact (h(A), h(rest), kappa) on', nwin, 'windows:',
              sorted(Counter(hs).items()), '(%.0f s)' % (time.time() - t0), flush=True)
        tot['sets'] += 1
        tot['H4_le_9'] += best[0] <= 9
        if tlimit and time.time() - t0 > tlimit:
            print('REAL time limit reached', flush=True)
            break
    print('REALTOT', ' '.join('%s=%d' % kv for kv in sorted(tot.items())), '(%.0f s)' % (time.time() - t0), flush=True)


if __name__ == '__main__':
    m = sys.argv[1]
    a = sys.argv[2:]
    if m == 'brute':
        mode_brute(*[int(t) for t in a[:7]], a[7])
    elif m == 'exh':
        mode_exh(*[int(t) for t in a])
    elif m == 'kcmp':
        mode_kcmp(int(a[0]), int(a[1]))
    elif m == 'hcmp':
        mode_hcmp(int(a[0]), int(a[1]))
    elif m == 'real':
        mode_real(a[0], int(a[1]), int(a[2]), int(a[3]) if len(a) > 3 else None)
