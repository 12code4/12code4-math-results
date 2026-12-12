#!/usr/bin/env python3
"""largeM_types_claude.py -- g(7), large-M lane (Claude Opus 5.5 agent, 2026-11-27).  stdlib only.

Symbolic ("type") version of the ZV dynamic programme of Theorem ZV (Entries 185, 187; Python reference
src/l3_zv_claude.py, whose kv / cost_v / dp logic is copied here with one change: floor(L/d) is replaced by a
floor *lower bound* oracle F(d)).  Notes: notes/g7-largeM-2026-11-claude.md.

Setting.  sigma = sqrt(M/7).  A "band prime" is a prime in (sigma, 7 sigma).  A set in the class Gamma_2 has every
element of the form s * p * q or s * p^2, p, q band primes, s in {1..6}.  Band primes are labels -1, -2, -3, -4;
the small primes 2, 3, 5 are themselves.  With x_i = p_i / sqrt(M) and z_ij = M / (p_i p_j) in (1/7, 7):

  floor(M / (c p_i p_j)) = floor(k_ij / c),  k_ij = floor(z_ij) in {0..6}        (two band units, exact)
  floor(M / (c p_i))     >= floor(sigma / c) >= floor(sigma1 / c)                 (one band unit, M >= 7 sigma1^2)
  floor(M / c)           >= floor(7 sigma1^2 / c)                                 (no band unit)
  d with >= 3 band units: d > sigma^3 > M (M > 343), floor = 0.

Every step of Theorem ZV uses floor(L/q) only as a lower bound on the number of multiples of q in I (the W'/ZK cap
q <= L/(h+i) <=> floor(L/q) >= h+i, and the ZV slack floor(L/q) - c(q)), and kappa is non-increasing in it.  So the
DP run with lower bounds F <= floor(M/q) is still an upper bound on h(A, I) on every window of length M.

Modes:
  dcase SIGMA1 [MAXLEAF]   every D-case type (6 cofactor-1 elements + one element of cofactor s in 1..6) on <= 4
                           band primes, every vertex in >= 3 elements; branch-and-bound over the floor vector k.
  gamma2 SIGMA1 LO HI       Gamma_2 types with LO..HI elements of cofactor >= 2 (same method).
  gsample SIGMA1 NCOF N SEED   N random Gamma_2 types with exactly NCOF cofactor elements (a sample).
  selftest                 compare the symbolic DP with l3_zv_claude.dp on real integer sets.
"""
import sys, itertools, math, time, os
from functools import lru_cache
from collections import Counter

GB = {1: 1, 2: 2, 3: 4, 4: 5, 5: 6, 6: 8}
INF = 10 ** 4
BIG = 60          # cap on floor values (slack never needs more than ~ 20)

# ---------------------------------------------------------------- floor oracle ---------------------------------
ORACLE = {'k': None, 's1': 35}


def set_oracle(kvec, sigma1):
    ORACLE['k'] = dict(kvec)
    ORACLE['s1'] = sigma1
    kv.cache_clear()


def floorM(primes, ex):
    """lower bound for floor(M / d), d = prod primes[j]^ex[j]"""
    nb = 0
    band = []
    c = 1
    for p, e in zip(primes, ex):
        if e == 0:
            continue
        if p < 0:
            nb += e
            band += [p] * e
        else:
            c *= p ** e
    if nb >= 3:
        return 0
    s1 = ORACLE['s1']
    if nb == 2:
        i, j = sorted(band)
        return ORACLE['k'][(i, j)] // c
    if nb == 1:
        return min(BIG, s1 // c)
    return min(BIG, (7 * s1 * s1) // c)


@lru_cache(maxsize=None)
def kv(G, E, h, zk=False):
    """as l3_zv_claude.kv, with floor(L/d) -> floorM"""
    ps = [p for p, _ in G]
    D0 = tuple(d for _, d in G)
    n = len(ps)
    divs = [()]
    for j in range(n):
        divs = [ex + (t,) for ex in divs for t in range(D0[j] + 1)]
    pieces = []
    for ex in divs:
        if sum(ex) < 2:
            continue
        c = h
        if not zk:
            for j in range(n):
                if ex[j]:
                    c = min(c, E[j] // ex[j])
        sig = floorM(ps, ex) - c
        if sig >= 1:
            pieces.append((ex, sig))
    best = [sum(D0)]

    def rec(start, rem, slacks, cnt):
        cost = cnt + sum(rem)
        if cost < best[0]:
            best[0] = cost
        if cnt + 1 >= best[0]:
            return
        for k in range(start, len(pieces)):
            ex, sig = pieces[k]
            if any(ex[j] > rem[j] for j in range(n)):
                continue
            ns = sorted(slacks + [sig])
            if all(ns[i] >= i + 1 for i in range(len(ns))):
                rec(k, tuple(rem[j] - ex[j] for j in range(n)), ns, cnt + 1)
    rec(0, D0, [], 0)
    return best[0]


def key(G):
    return tuple(sorted(G.items()))


def cost_v(G, eS, h):
    worst = 0
    ps = sorted(G)
    for t in itertools.product(*[range(G[p] + 1) for p in ps]):
        if not any(t):
            continue
        D = [(p, d) for p, d in zip(ps, t) if d]
        k = kv(tuple(D), tuple(eS[p] - d for p, d in D), max(h, 0))
        if k > worst:
            worst = k
    return worst


def kap_zk(G, h):
    if not G:
        return 0
    ps = sorted(G)
    return kv(tuple((p, G[p]) for p in ps), tuple(0 for _ in ps), max(h, 0), True)


def mul(fs):
    out = {}
    for f in fs:
        for p, e in f.items():
            out[p] = out.get(p, 0) + e
    return out


def dp(fa, peels=(2, 3, 4), zv=True, base=True):
    """fa: list of exponent dicts (symbolic elements).  Same transitions as l3_zv_claude.dp."""
    n = len(fa)
    H = {0: 0}
    for mask in range(1, 1 << n):
        idx = [i for i in range(n) if mask >> i & 1]
        m = len(idx)
        best = GB[m] if (base and m in GB) else INF
        eS = mul([fa[i] for i in idx])
        for i in idx:
            rest = mask & ~(1 << i)
            r = {p: e for p, e in fa[i].items() if any(p in fa[j] for j in idx if j != i)}
            hr = H[rest]
            if hr + 1 >= best:
                continue
            c = max(1, kap_zk(r, hr))
            if zv and c > 1:
                c = min(c, max(1, cost_v(r, eS, hr)))
            best = min(best, hr + c)
        for t in peels:
            if t >= m:
                continue
            for T in itertools.combinations(idx, t):
                rest = mask
                for i in T:
                    rest &= ~(1 << i)
                hr = H[rest]
                if hr + 1 >= best:
                    continue
                G = mul([fa[i] for i in T])
                c = kap_zk(G, hr)
                if zv and hr + c >= best:
                    c = min(c, cost_v(G, eS, hr))
                best = min(best, hr + c)
        H[mask] = best
    return H


def staged(fa, base=True):
    """H_ZV with peels added in stages (any subfamily of transitions is a valid bound, Theorem ZV)."""
    full = (1 << len(fa)) - 1
    Hv = INF
    for peels in ((), (2,), (2, 3), (2, 3, 4)):
        Hv = min(Hv, dp(fa, peels, base=base)[full])
        if Hv <= 9:
            STATS['stage_%d' % len(peels)] += 1
            return Hv
    return Hv


# ---------------------------------------------------------------- types -----------------------------------------
SMALLF = {1: {}, 2: {2: 1}, 3: {3: 1}, 4: {2: 2}, 5: {5: 1}, 6: {2: 1, 3: 1}}


def slots(k):
    return [(i, j) for i in range(k) for j in range(i, k)]


def elem(slot, s):
    """slot (i, j) with i <= j, vertex labels 0..3 -> band labels -1..-4"""
    i, j = slot
    f = dict(SMALLF[s])
    f[-1 - i] = f.get(-1 - i, 0) + 1
    f[-1 - j] = f.get(-1 - j, 0) + 1
    return f


def bandkey(slot):
    i, j = slot
    return tuple(sorted((-1 - i, -1 - j)))


# ------------------------------------------- realizability (closed relaxation, Fourier-Motzkin) ---------------
L7 = math.log(7.0)


def interval(kk):
    lo = math.log(kk) if kk >= 1 else -L7
    hi = math.log(kk + 1) if kk <= 5 else L7
    return lo, hi


def fm_feasible(cons, nv, tol=1e-9):
    """cons: list of (a: tuple of ints, b) meaning a.w <= b.  Closed system.  Returns False only if infeasible
    (up to tol in the safe direction)."""
    def norm(cs):
        best = {}
        for a, b in cs:
            if all(x == 0 for x in a):
                if b < -tol:
                    return None
                continue
            g = 0
            for x in a:
                g = math.gcd(g, abs(x))
            a2 = tuple(x // g for x in a)
            b2 = b / g
            if a2 not in best or b2 < best[a2]:
                best[a2] = b2
        return list(best.items())
    cs = norm(cons)
    if cs is None:
        return False
    for v in range(nv):
        pos = [(a, b) for a, b in cs if a[v] > 0]
        neg = [(a, b) for a, b in cs if a[v] < 0]
        zer = [(a, b) for a, b in cs if a[v] == 0]
        new = list(zer)
        for ap, bp in pos:
            for an, bn in neg:
                lp, ln = ap[v], -an[v]
                a = tuple(ln * x + lp * y for x, y in zip(ap, an))
                new.append((a, ln * bp + lp * bn))
        cs = norm(new)
        if cs is None:
            return False
        if len(cs) > 20000:
            return True       # give up: conservative (do not prune)
    return True


def realizable(k, kvals, fixed_eq=None):
    """k vertices; kvals: dict slot -> (lo_k, hi_k) integer range for floor(z_slot).  fixed_eq: (slot, s) with
    z_slot = s exactly (the max element), or None.  Closed relaxation: True unless provably infeasible."""
    cons = []
    for (i, j), (lo_k, hi_k) in kvals.items():
        lo = interval(lo_k)[0]
        hi = interval(hi_k)[1]
        a = [0] * k
        a[i] += 1
        a[j] += 1
        cons.append((tuple(a), hi))
        cons.append((tuple(-x for x in a), -lo))
    if fixed_eq is not None:
        (i, j), s = fixed_eq
        a = [0] * k
        a[i] += 1
        a[j] += 1
        v = math.log(s)
        cons.append((tuple(a), v))
        cons.append((tuple(-x for x in a), -v))
    return fm_feasible(cons, k)


# ------------------------------------------- branch and bound over floor vectors ------------------------------
STATS = Counter()


def run_type(k, elems, sigma1, leaves_out, maxleaf=10 ** 6):
    """elems: list of (slot, s).  Returns (#leaves checked, list of failing realizable full k-vectors)."""
    fa = [elem(sl, s) for sl, s in elems]
    sl_all = slots(k)
    lb0 = {sl: 0 for sl in sl_all}
    for sl, s in elems:
        lb0[sl] = max(lb0[sl], s)
    maxcands = [(sl, s) for sl, s in elems]
    fails = []
    nodes = [0]

    def feasible_any(rng):
        if os.environ.get('LARGEM_NOREAL'):
            return True
        for sl, s in maxcands:
            lo, hi = rng[sl]
            if lo <= s <= hi:
                r2 = dict(rng)
                r2[sl] = (s, s)
                if realizable(k, r2, (sl, s)):
                    return True
        return False

    def rec(rng):
        nodes[0] += 1
        if nodes[0] > maxleaf:
            raise RuntimeError('node cap')
        if not feasible_any(rng):
            STATS['pruned_infeasible'] += 1
            return
        kvec = {bandkey(sl): rng[sl][0] for sl in sl_all}
        set_oracle(kvec, sigma1)
        Hv = staged(fa, base=not os.environ.get('LARGEM_NOBASE'))
        if Hv <= 9:
            STATS['closed_H%d' % Hv] += 1
            return
        # branch on the first non-fixed slot
        for sl in sl_all:
            lo, hi = rng[sl]
            if lo < hi:
                r1 = dict(rng)
                r1[sl] = (lo, lo)
                rec(r1)
                r2 = dict(rng)
                r2[sl] = (lo + 1, hi)
                rec(r2)
                return
        STATS['FAIL_leaf'] += 1
        fails.append(dict(rng))
        leaves_out.append((k, elems, dict(rng)))
    rng0 = {sl: (lb0[sl], 6) for sl in sl_all}
    rec(rng0)
    return nodes[0], fails


def canon(k, elems):
    best = None
    for perm in itertools.permutations(range(k)):
        e2 = tuple(sorted((tuple(sorted((perm[i], perm[j]))), s) for (i, j), s in elems))
        if best is None or e2 < best:
            best = e2
    return best


def degree_ok(k, elems):
    for v in range(k):
        if sum(1 for (i, j), s in elems if v in (i, j)) < 3:
            return False
    return True


def dcase_types():
    out = set()
    for k in (2, 3, 4):
        sl = slots(k)
        for B in itertools.combinations(sl, 6):
            for asl in sl:
                for s in range(1, 7):
                    if s == 1 and asl in B:
                        continue
                    elems = [(b, 1) for b in B] + [(asl, s)]
                    if not degree_ok(k, elems):
                        continue
                    if len({v for e, _ in elems for v in e}) != k:
                        continue
                    out.add((k, canon(k, elems)))
    return sorted(out)


def gamma2_types(ncof, ncof_min=0):
    """Gamma_2 types: 7 distinct elements (slot, s), s in 1..6, on k <= 4 band primes, every vertex in >= 3
    elements, with ncof_min <= #{s >= 2} <= ncof.  Generated as slot multisets, then distinct cofactors per slot."""
    out = set()
    for k in (2, 3, 4):
        sl = slots(k)
        for ms in itertools.combinations_with_replacement(range(len(sl)), 7):
            c = Counter(ms)
            if max(c.values()) > 6:
                continue
            el = [(sl[i], 1) for i in ms]
            if not degree_ok(k, el) or len({v for e, _ in el for v in e}) != k:
                continue
            choices = []
            for i, m in sorted(c.items()):
                choices.append([[(sl[i], s) for s in cs] for cs in itertools.combinations(range(1, 7), m)])
            for pick in itertools.product(*choices):
                E = [e for part in pick for e in part]
                nc = sum(1 for _, s in E if s >= 2)
                if nc > ncof or nc < ncof_min:
                    continue
                out.add((k, canon(k, E)))
    return sorted(out)


def mode_types(which, sigma1, extra):
    t0 = time.time()
    if which == 'dcase':
        types = dcase_types()
    else:
        types = gamma2_types(extra[1], extra[0])
    print('# %s types: %d (enumerated in %.1f s), sigma1 = %d, M1 = 7 sigma1^2 = %d' % (
        which, len(types), time.time() - t0, sigma1, 7 * sigma1 * sigma1))
    sys.stdout.flush()
    leaves = []
    tot_nodes = 0
    nfailtypes = 0
    for n_t, (k, elems) in enumerate(types):
        try:
            nodes, fails = run_type(k, list(elems), sigma1, leaves)
        except RuntimeError:
            print('CAP', k, elems)
            nfailtypes += 1
            continue
        tot_nodes += nodes
        if fails:
            nfailtypes += 1
            print('FAILTYPE', k, elems, 'leaves', len(fails))
            for f in fails[:3]:
                print('   ', sorted(f.items()))
        if n_t % 200 == 0:
            print('# progress %d / %d, nodes %d, %.1f s, %s' % (n_t, len(types), tot_nodes, time.time() - t0,
                                                               dict(STATS)))
            sys.stdout.flush()
    print('# done: types %d, failing types %d, nodes %d, stats %s, time %.1f s' % (
        len(types), nfailtypes, tot_nodes, dict(sorted(STATS.items())), time.time() - t0))


def mode_gsample(sigma1, ncof, nsamp, seed):
    """random Gamma_2 types with exactly ncof elements of cofactor >= 2 (uniform over (k, element sets) by
    rejection; a sample, not exhaustive)"""
    import random
    rng = random.Random(seed)
    t0 = time.time()
    seen = set()
    leaves = []
    nfail = 0
    tries = 0
    while len(seen) < nsamp and tries < 10 ** 7:
        tries += 1
        k = rng.choice((2, 3, 3, 4, 4, 4))
        sl = slots(k)
        one = [(x, 1) for x in sl]
        cof = [(x, s) for x in sl for s in range(2, 7)]
        if ncof > len(cof) or 7 - ncof > len(one):
            continue
        E = rng.sample(one, 7 - ncof) + rng.sample(cof, ncof)
        if not degree_ok(k, E) or len({v for e, _ in E for v in e}) != k:
            continue
        key_ = (k, canon(k, E))
        if key_ in seen:
            continue
        seen.add(key_)
        try:
            nodes, fails = run_type(k, list(key_[1]), sigma1, leaves)
        except RuntimeError:
            print('CAP', key_)
            nfail += 1
            continue
        if fails:
            nfail += 1
            print('FAILTYPE', key_, 'leaves', len(fails))
    print('# gsample ncof %d: types %d (tries %d), failing %d, stats %s, %.1f s' % (
        ncof, len(seen), tries, nfail, dict(sorted(STATS.items())), time.time() - t0))


# ------------------------------------------------------------------ selftest --------------------------------------
def selftest(nsets):
    """Compare the symbolic DP with l3_zv_claude.dp on real Gamma_2 sets: H_sym must be >= H_real (the oracle is a
    lower bound on floors), and equal when the one-unit floors are generous."""
    import random
    sys.path.insert(0, __file__.rsplit('/', 1)[0])
    import l3_zv_claude as Z
    rng = random.Random(1)
    from math import isqrt

    def isprime(n):
        if n < 2:
            return False
        for d in range(2, isqrt(n) + 1):
            if n % d == 0:
                return False
        return True
    st = Counter()
    t0 = time.time()
    tries = 0
    while st['sets'] < nsets and tries < 200000:
        tries += 1
        M = rng.randint(9000, 60000)
        sig = math.sqrt(M / 7)
        k = rng.choice((3, 4))
        lo, hi = int(sig) + 1, int(7 * sig)
        cand = [p for p in range(max(lo, 11), hi) if isprime(p)]
        P = rng.sample(cand, k)
        allel = []
        for i in range(k):
            for j in range(i, k):
                for s in range(1, 7):
                    v = s * P[i] * P[j]
                    if M / 7 < v <= M:
                        allel.append(((i, j), s, v))
        if len(allel) < 7:
            continue
        E = rng.sample(allel, 7)
        vals = [v for _, _, v in E]
        if len(set(vals)) < 7:
            continue
        Mx = max(vals)
        sigx = math.sqrt(Mx / 7)
        if not all(sigx < p < 7 * sigx for p in P):
            continue
        if not degree_ok(k, [(sl, s) for sl, s, _ in E]):
            continue
        A = tuple(sorted(vals))
        Hr = Z.dp(A, Mx, (2,), 'zv')[127]
        kvec = {}
        for i in range(k):
            for j in range(i, k):
                kvec[(-1 - i, -1 - j)] = min(6, Mx // (P[i] * P[j]))
                kvec[tuple(sorted((-1 - i, -1 - j)))] = kvec[(-1 - i, -1 - j)]
        set_oracle(kvec, int(sigx))
        fa = [elem(sl, s) for sl, s, _ in E]
        Hs = dp(fa, (2,))[127]
        st['sets'] += 1
        print('SET', Mx, A, 'Hreal', Hr, 'Hsym', Hs, 'k', k, 'sig1', int(sigx), '%.1f s' % (time.time() - t0))
        sys.stdout.flush()
        if Hs < Hr:
            st['VIOL'] += 1
            print('VIOL', A, Hr, Hs)
        elif Hs == Hr:
            st['equal'] += 1
        else:
            st['sym_weaker'] += 1
        st['Hr%d' % Hr] += 1
    print('# selftest', dict(sorted(st.items())), 'time %.1f s' % (time.time() - t0))


if __name__ == '__main__':
    mode = sys.argv[1]
    if mode == 'dcase':
        mode_types('dcase', int(sys.argv[2]), None)
    elif mode == 'gamma2':
        mode_types('gamma2', int(sys.argv[2]), (int(sys.argv[3]), int(sys.argv[4])))
    elif mode == 'gsample':
        mode_gsample(int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]))
    elif mode == 'selftest':
        selftest(int(sys.argv[2]))
