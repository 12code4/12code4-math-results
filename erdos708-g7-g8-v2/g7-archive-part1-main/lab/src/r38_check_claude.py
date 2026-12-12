#!/usr/bin/env python3
"""r38_check_claude.py -- referee R38 of Entry 178 (Lemma ZK, Theorem ZI), Claude Opus 5.5 agent, 2026-11-27.

Independent checker, written from the definitions (Entry 0 sec. 1, Entry 17, the note's sec. 1-2) WITHOUT
reusing any code from src/zienum_partb_claude.c or src/zibrute_partb_claude.c.  Stdlib only.

  h(S, I)  = min |B|, B subset of I = {x+1, ..., x+L}, prod S | prod B          (exact; 0/1 DP over capped
             valuation tuples, dict based; cross-checked against plain subset enumeration on tiny cases)
  kappa_L(G; h) = least k such that G | q_1..q_s p_1..p_m, s + m <= k, the q_i composite, sorted
             q_(1) >= q_(2) >= ..., q_(i) <= L/(h+i), p_j primes.
             * kappa_lit: literal definition, q ranges over ALL composites <= cap (not only divisors of G)
             * kappa_div: q restricted to divisors of the remaining part of G (WLOG, see report); used at large L
  H(S)     = Theorem ZI subset DP with chosen transitions (base g(|S|), ZK step, peels |T| = 2, 3).

Modes:
  brute SEED NSETS LLO LHI NWIN [NLO NHI]  random sets A (n = NLO..NHI, default 2..6, L in [LLO, LHI], L >= max A; sometimes L > max A),
                                  random + adversarial windows; checks ZK, pair peel, triple peel, ZI (several
                                  variants), and negative controls.
  exh LMAX NMAX XMAX [LMIN]       exhaustive: every A with 2 <= |A| <= NMAX and max A = L, L in [LMIN, LMAX],
                                  every offset x in [0, min(XMAX, period)); all rows on all subsets of A
  kcmp SEED N                     kappa_lit vs kappa_div on random G, h, L (L <= 60)
  hcmp SEED N                     exact_h vs subset enumeration on tiny cases
  zset FILE [MAXSETS] [PEEL]      recompute H (base g, ZK, pairs [, triples if PEEL=3]) for "ZSET a1..a7 H h" lines
                                  (L = max A) and compare with the C filter's h; also reads "SET a1..a7" lines
                                  (residual sets: C says H > 9) and reports my H
"""
import sys, random, itertools, math
from functools import lru_cache

# ---------- arithmetic ----------
def factor(n):
    f = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            f[d] = f.get(d, 0) + 1
            n //= d
        d += 1
    if n > 1:
        f[n] = f.get(n, 0) + 1
    return f

def is_prime(n):
    if n < 2:
        return False
    d = 2
    while d * d <= n:
        if n % d == 0:
            return False
        d += 1
    return True

def omega_big(f):
    return sum(f.values())

def fprod(fs):
    out = {}
    for f in fs:
        for p, e in f.items():
            out[p] = out.get(p, 0) + e
    return out

def shared_part(S, a):
    """r_S(a) as a factor dict: primes of a dividing prod(S \\ a), with exponent v_p(a)."""
    fa = factor(a)
    rest = [b for b in S if b != a]
    return {p: e for p, e in fa.items() if any(b % p == 0 for b in rest)}

# ---------- kappa ----------
COMPOSITES = {}
def composites_upto(c):
    if c not in COMPOSITES:
        COMPOSITES[c] = [q for q in range(c, 3, -1) if not is_prime(q)]
    return COMPOSITES[c]

def kappa_lit(G, h, L, kmax=None):
    """Literal W' definition (q any composite <= cap, sorted descending)."""
    primes = sorted(G)
    e0 = tuple(G[p] for p in primes)
    best = [sum(e0)]  # all prime pieces
    if kmax is None:
        kmax = best[0]
    qv = {}
    def vq(q):
        if q not in qv:
            qv[q] = tuple(_v(q, p) for p in primes)
        return qv[q]
    seen = {}
    def dfs(rem, i, prevmax, s):
        # rem: remaining exponents; i: index of next composite piece (1-based); s pieces used
        tot = s + sum(rem)
        if tot < best[0]:
            best[0] = tot
        key = (rem, i, prevmax)
        if key in seen and seen[key] <= s:
            return
        seen[key] = s
        if s + 1 >= best[0]:
            return
        cap = min(L // (h + i), prevmax)
        if cap < 4:
            return
        for q in composites_upto(cap):
            v = vq(q)
            if not any(v[j] and rem[j] for j in range(len(rem))):
                continue  # coprime to what is left: never lowers the cost
            nrem = tuple(max(0, rem[j] - v[j]) for j in range(len(rem)))
            dfs(nrem, i + 1, q, s + 1)
    dfs(e0, 1, 10**18, 0)
    return best[0]

def _v(n, p):
    e = 0
    while n % p == 0:
        n //= p
        e += 1
    return e

def kappa_div(G, h, L):
    """Same quantity, q restricted to divisors (>= composite) of the remaining part of G; memoised."""
    primes = tuple(sorted(G))
    e0 = tuple(G[p] for p in primes)
    return _kdiv(primes, e0, h, L)

@lru_cache(maxsize=None)
def _kdiv(primes, e0, h, L):
    best = sum(e0)
    @lru_cache(maxsize=None)
    def f(rem, i, prevmax):
        # least (pieces) to pay rem with composite pieces of index >= i bounded by prevmax, plus primes
        res = sum(rem)
        cap = min(L // (h + i), prevmax)
        if cap < 4 or res <= 1:
            return res
        # every divisor d of rem with Omega(d) >= 2 and d <= cap is a candidate composite piece
        for d in _divisors_le(primes, rem, cap):
            nrem = tuple(rem[j] - _v(d, primes[j]) for j in range(len(rem)))
            c = 1 + f(nrem, i + 1, d)
            if c < res:
                res = c
        return res
    return f(e0, 1, 10**18)

def _divisors_le(primes, rem, cap):
    out = [(1, 0)]
    for j, p in enumerate(primes):
        new = []
        for d, om in out:
            pw = 1
            for t in range(rem[j] + 1):
                if d * pw > cap:
                    break
                new.append((d * pw, om + t))
                pw *= p
        out = new
    return [d for d, om in out if om >= 2]

# ---------- exact h ----------
def window_vals(x, L, primes, caps):
    rows = []
    for t in range(x + 1, x + L + 1):
        row = []
        for p, c in zip(primes, caps):
            e = 0
            u = t
            while e < c and u % p == 0:
                u //= p
                e += 1
            row.append(e)
        rows.append(tuple(row))
    return rows

def exact_h(need, rows):
    """need: tuple of required exponents; rows: capped valuation tuples of window elements (same prime order).
    0/1 DP: dict state -> min count."""
    if not any(need):
        return 0
    idx = [j for j in range(len(need)) if need[j]]
    nd = tuple(need[j] for j in idx)
    target = nd
    dist = {tuple(0 for _ in nd): 0}
    for r in rows:
        rv = tuple(min(r[j], need[j]) for j in idx)
        if not any(rv):
            continue
        upd = {}
        for s, c in dist.items():
            s2 = tuple(min(nd[k], s[k] + rv[k]) for k in range(len(nd)))
            if s2 == s:
                continue
            old = dist.get(s2)
            if (old is None or old > c + 1) and (upd.get(s2) is None or upd[s2] > c + 1):
                upd[s2] = c + 1
        for s2, c in upd.items():
            if dist.get(s2) is None or dist[s2] > c:
                dist[s2] = c
    return dist.get(target, None)

def h_subset_enum(S, x, L):
    P = 1
    for a in S:
        P *= a
    I = list(range(x + 1, x + L + 1))
    for k in range(0, L + 1):
        for B in itertools.combinations(I, k):
            pr = 1
            for b in B:
                pr *= b
            if pr % P == 0:
                return k
    return None

# ---------- ZI DP ----------
G_BASE = {1: 1, 2: 2, 3: 4, 4: 5, 5: 6, 6: 8}

def zi_H(A, L, base=(1, 2, 3, 4, 5, 6), peel=(2, 3), zk=True, kfun=None, hshift=0):
    """Subset DP of Theorem ZI on the elements of A (tuple), window length L.
    hshift: negative-control knob (kappa evaluated at H - hshift)."""
    if kfun is None:
        kfun = kappa_div
    n = len(A)
    fa = [factor(a) for a in A]
    H = {0: 0}
    for mask in range(1, 1 << n):
        S = [A[i] for i in range(n) if mask >> i & 1]
        m = len(S)
        best = G_BASE[m] if m in base else 10**6
        if zk:
            for i in range(n):
                if not mask >> i & 1:
                    continue
                rest = mask & ~(1 << i)
                r = shared_part(S, A[i])
                k = kfun(r, max(0, H[rest] - hshift), L) if r else 0
                best = min(best, H[rest] + max(1, k))
        for t in peel:
            if t >= m:
                continue
            idxs = [i for i in range(n) if mask >> i & 1]
            for T in itertools.combinations(idxs, t):
                rest = mask
                for i in T:
                    rest &= ~(1 << i)
                G = fprod([fa[i] for i in T])
                best = min(best, H[rest] + kfun(G, max(0, H[rest] - hshift), L))
        H[mask] = best
    return H[(1 << n) - 1]

# ---------- brute mode ----------
def rand_set(rng, L, n, smooth):
    pool = list(range(2, L + 1))
    if smooth:
        sm = [x for x in pool if max(factor(x)) <= 13]
        if len(sm) >= n:
            pool = sm
    return sorted(rng.sample(pool, n))

def adversarial_x(rng, primes, caps, L):
    j = rng.randrange(len(primes))
    q = primes[j] ** caps[j]
    base = rng.randrange(1, 10**6) * q
    c = rng.randrange(4)
    if c == 0:
        x = base           # window starts right after a multiple of q
    elif c == 1:
        x = base - L       # window ends at a multiple of q
    elif c == 2:
        x = base - L - 1   # window ends right before
    else:
        x = base - rng.randrange(L)  # contains it
    return max(0, x)

def check_set(A, L, windows, stats, verbose=True):
    """A: sorted tuple, max A <= L.  For each window: exact h for all subsets, then the rows."""
    n = len(A)
    PA = fprod([factor(a) for a in A])
    primes = sorted(PA)
    caps = [PA[p] for p in primes]
    sub_need = {}
    for mask in range(1 << n):
        f = fprod([factor(A[i]) for i in range(n) if mask >> i & 1])
        sub_need[mask] = tuple(f.get(p, 0) for p in primes)
    # window-free bounds (Theorem ZI variants)
    Hfull = zi_H(A, L)                                   # base g(1..6), ZK, pairs, triples
    Hno3 = zi_H(A, L, base=(1, 2, 4, 5, 6))              # without g(3)
    Hnob = zi_H(A, L, base=())                           # no base bounds at all
    Hzk = zi_H(A, L, base=(), peel=())                   # pure ZK chain
    Hzk3 = zi_H(A, L, base=(), peel=(3,))                # ZK chain + triple peels only (no base, no pairs)
    for x in windows:
        rows = window_vals(x, L, primes, caps)
        h = {mask: exact_h(sub_need[mask], rows) for mask in range(1 << n)}
        for mask in range(1, 1 << n):
            S = [A[i] for i in range(n) if mask >> i & 1]
            for i in range(n):
                if not mask >> i & 1:
                    continue
                rest = mask & ~(1 << i)
                r = shared_part(S, A[i])
                k = kappa_div(r, h[rest], L) if r else 0
                stats['ZK'] += 1
                if k >= 2:
                    stats['ZK_k2'] += 1
                if h[mask] > h[rest] + max(1, k):
                    stats['ZK_viol'] += 1
                    if verbose:
                        print('ZK VIOLATION', A, L, x, S, A[i], h[mask], h[rest], k)
                elif k >= 2 and h[mask] == h[rest] + k:
                    stats['ZK_tight_k2'] += 1
                if A[i] == max(S) and k >= 2:
                    stats['ZK_k2_amax'] += 1
                if L > max(S) and k >= 2:
                    stats['ZK_k2_Lbig'] += 1
                # controls
                if h[rest] >= 1:
                    kn = kappa_div(r, h[rest] - 1, L) if r else 0
                    if h[mask] > h[rest] + max(1, kn):
                        stats['N1_viol'] += 1
                if h[mask] > h[rest] + 1:
                    stats['N2_viol'] += 1
            for t in (2, 3):
                if t > len(S):
                    continue
                idxs = [i for i in range(n) if mask >> i & 1]
                for T in itertools.combinations(idxs, t):
                    rest = mask
                    for i in T:
                        rest &= ~(1 << i)
                    G = fprod([factor(A[i]) for i in T])
                    k = kappa_div(G, h[rest], L)
                    stats['P%d' % t] += 1
                    if h[mask] > h[rest] + k:
                        stats['P%d_viol' % t] += 1
                        if verbose:
                            print('PEEL VIOLATION', t, A, L, x, S, [A[i] for i in T], h[mask], h[rest], k)
                    if h[rest] >= 1:
                        kn = kappa_div(G, h[rest] - 1, L)
                        if h[mask] > h[rest] + kn:
                            stats['N4_viol'] += 1
        full = (1 << n) - 1
        stats['ZI'] += 1
        for name, HH in (('ZIfull', Hfull), ('ZIno3', Hno3), ('ZInob', Hnob), ('ZIzk', Hzk), ('ZIzk3', Hzk3)):
            if h[full] > HH:
                stats[name + '_viol'] += 1
                if verbose:
                    print('ZI VIOLATION', name, A, L, x, h[full], HH)
            if h[full] == HH:
                stats[name + '_tight'] += 1

def mode_brute(seed, nsets, llo, lhi, nwin, nlo=2, nhi=6):
    rng = random.Random(seed)
    from collections import Counter
    stats = Counter()
    for it in range(nsets):
        L = rng.randint(llo, lhi)
        n = rng.randint(nlo, nhi)
        smooth = rng.random() < 0.6
        Lmax = L if rng.random() < 0.7 else rng.randint(max(n + 1, L // 2), L)  # sometimes max A < L
        A = tuple(rand_set(rng, Lmax, n, smooth))
        if max(A) < Lmax and rng.random() < 0.7:
            A = tuple(sorted(set(A[:-1]) | {Lmax})) if Lmax not in A else A
            if len(A) != n:
                continue
        PA = fprod([factor(a) for a in A])
        st = 1
        for e in PA.values():
            st *= e + 1
        if st > 6000:
            stats['skipped'] += 1
            continue
        primes = sorted(PA)
        caps = [PA[p] for p in primes]
        wins = []
        for w in range(nwin):
            if w % 2 == 0:
                wins.append(rng.randrange(0, 10**12))
            else:
                wins.append(adversarial_x(rng, primes, caps, L))
        check_set(A, L, wins, stats)
        stats['sets'] += 1
    print('BRUTE seed %d nsets %d L %d-%d nwin %d :' % (seed, nsets, llo, lhi, nwin),
          ' '.join('%s=%d' % (k, v) for k, v in sorted(stats.items())))

def mode_exh(lmax, nmax, xmax, lmin=None):
    """Every set S of size 2..nmax with max S = L for L in [lmin, lmax], every window offset x in [0, xmax),
    plus x = P - k (windows just below the period) -- all ZK / peel / ZI rows."""
    from collections import Counter
    stats = Counter()
    if lmin is None:
        lmin = lmax
    for L in range(lmin, lmax + 1):
        for n in range(2, nmax + 1):
            for rest in itertools.combinations(range(2, L), n - 1):
                A = tuple(sorted(rest + (L,)))
                PA = fprod([factor(a) for a in A])
                period = 1
                for p, e in PA.items():
                    period *= p ** e
                wins = list(range(min(xmax, period)))
                check_set(A, L, wins, stats)
                stats['sets'] += 1
    print('EXH L %d-%d n<=%d x<%d :' % (lmin, lmax, nmax, xmax), ' '.join('%s=%d' % (k, v) for k, v in sorted(stats.items())))

def mode_kcmp(seed, N):
    rng = random.Random(seed)
    bad = 0
    for _ in range(N):
        L = rng.randint(8, 60)
        h = rng.randint(0, 8)
        x = 1
        for _ in range(rng.randint(1, 5)):
            x *= rng.choice([2, 2, 2, 3, 3, 5, 7, 11, 13])
        G = factor(x)
        a, b = kappa_lit(G, h, L), kappa_div(G, h, L)
        if a != b:
            bad += 1
            print('KCMP MISMATCH', x, h, L, a, b)
    print('KCMP seed %d N %d mismatches %d' % (seed, N, bad))

def mode_hcmp(seed, N):
    rng = random.Random(seed)
    bad = 0
    done = 0
    for _ in range(N):
        L = rng.randint(4, 11)
        n = rng.randint(1, 3)
        A = tuple(sorted(rng.sample(range(2, L + 1), n)))
        x = rng.randrange(0, 5000)
        PA = fprod([factor(a) for a in A])
        primes = sorted(PA)
        caps = [PA[p] for p in primes]
        h1 = exact_h(tuple(caps), window_vals(x, L, primes, caps))
        h2 = h_subset_enum(A, x, L)
        done += 1
        if h1 != h2:
            bad += 1
            print('HCMP MISMATCH', A, x, L, h1, h2)
    print('HCMP seed %d N %d mismatches %d' % (seed, done, bad))

def mode_zset(fname, maxsets=None, peel=2):
    peels = (2,) if peel == 2 else (2, 3)
    nz = nmis = nset = nset_le9 = 0
    from collections import Counter
    hist = Counter()
    with open(fname) as fh:
        for line in fh:
            w = line.split()
            if not w:
                continue
            if w[0] == 'ZSET':
                A = tuple(int(t) for t in w[1:8])
                hc = int(w[9])
                # the C filter reports the ZK-chain value when it is <= 9, else the value with peels
                hm = zi_H(A, max(A), peel=())
                if hm > 9:
                    hm = zi_H(A, max(A), peel=peels)
                nz += 1
                hist[(hc, hm)] += 1
                if hm != hc:
                    nmis += 1
                    if nmis <= 20:
                        print('ZSET MISMATCH', A, 'C', hc, 'mine', hm)
            elif w[0] == 'SET':
                A = tuple(int(t) for t in w[1:8])
                hm = zi_H(A, max(A), peel=peels)
                nset += 1
                hist[('SET', hm)] += 1
                if hm <= 9:
                    nset_le9 += 1
                    print('SET with my H <= 9 (C left it):', A, hm)
            else:
                continue
            if maxsets and nz + nset >= maxsets:
                break
    print('ZSETCHK %s peel %s: ZSET %d mismatches %d | SET %d mine<=9 %d | hist %s' % (
        fname, peels, nz, nmis, nset, nset_le9, dict(sorted(hist.items(), key=str))))

if __name__ == '__main__':
    m = sys.argv[1]
    if m == 'brute':
        mode_brute(*[int(t) for t in sys.argv[2:]])
    elif m == 'exh':
        mode_exh(int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]) if len(sys.argv) > 5 else None)
    elif m == 'kcmp':
        mode_kcmp(int(sys.argv[2]), int(sys.argv[3]))
    elif m == 'hcmp':
        mode_hcmp(int(sys.argv[2]), int(sys.argv[3]))
    elif m == 'zset':
        mode_zset(sys.argv[2], int(sys.argv[3]) if len(sys.argv) > 3 and sys.argv[3] != '0' else None,
                  int(sys.argv[4]) if len(sys.argv) > 4 else 2)
