#!/usr/bin/env python3
"""l3_zv_claude.py -- lane 3 of g(7) part B (Claude Opus 5.5 agent, 2026-11-27).  stdlib only (numpy for 'brute').

Lemma ZV (valuation-capped ZK step) and Lemma PV (valuation-capped peel), and the DP 'ZV' that uses them in place of
Theorem ZI's ZK steps and peels.  See notes/g7-partb-lane3-2026-11-claude.md, sections 2-3.

Definitions (window I of length L, S a set of distinct integers in [2, L], e_p(S) = v_p(prod S)):
  For a 'need' G = prod p^{D_p} with D_p >= 1 and an 'allowance' E_p >= 0 (an upper bound on v_p of the product of
  the set already chosen, known whenever that set is short at p), and an upper bound h on the size of that set:
  a composite piece q | G gets slack  sigma(q) = floor(L/q) - min(h, min_{p | q} floor(E_p / v_p(q))),
  and a list of composite pieces q_1..q_s (product dividing G) is feasible iff, sorted by slack ascending,
  sigma_(i) >= i for all i.  kv(G, E, h, L) = min over feasible lists of  s + Omega(G / prod q_i).
  ZV step  (S, a):  r = r_S(a);  cost = max(1, max_{0 <= D <= v(r), D != 0} kv(prod p^{D_p}, (e_p(S) - D_p), h', L))
  PV peel  (S, T):  G0 = prod T; cost = max_{0 <= D <= v(G0), D != 0} kv(prod p^{D_p}, (e_p(S) - D_p), h'', L)
  (D = 0 costs 0.)  h' = H(S \\ a), h'' = H(S \\ T).

Modes:
  zv SETFILE [peels]         read 'SET a1 .. a7' lines (gz ok), print H_ZI-style and H_ZV for each; summary
  brute SEED NSETS LLO LHI NWIN NLO NHI STYLE   exact-h brute force of the ZV and PV rows (imports R40's exact h)
  exh LMIN LMAX NLO NHI XMAX TMAX            the same rows for every A with max A = L, every offset x < XMAX
                                             (PV for 2 <= |T| <= TMAX)
"""
import sys, gzip, itertools, random, time
from functools import lru_cache
from collections import Counter

GB = {1: 1, 2: 2, 3: 4, 4: 5, 5: 6, 6: 8}
INF = 10 ** 4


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


def mul(fs):
    out = {}
    for f in fs:
        for p, e in f.items():
            out[p] = out.get(p, 0) + e
    return out


@lru_cache(maxsize=None)
def kv(G, E, h, L, zk=False, off=0):
    """G: tuple of (p, D_p >= 1); E: tuple of allowances E_p (same order).  zk=True: the plain W'/ZK cap
    (min(h, .) replaced by h), used for comparison only."""
    ps = [p for p, _ in G]
    D0 = tuple(d for _, d in G)
    n = len(ps)
    # all composite divisors of G with their slack
    divs = [((), 1)]
    for j, p in enumerate(ps):
        nd = []
        for ex, d in divs:
            pw = 1
            for t in range(D0[j] + 1):
                if d * pw > L:
                    break
                nd.append((ex + (t,), d * pw))
                pw *= p
        divs = nd
    pieces = []
    for ex, d in divs:
        om = sum(ex)
        if om < 2:
            continue
        if zk:
            c = h
        else:
            c = h
            for j in range(n):
                if ex[j]:
                    c = min(c, E[j] // ex[j])
        sig = L // d - c + off
        if sig >= 1:
            pieces.append((ex, sig))
    best = [sum(D0)]

    # search multisets of pieces (index nondecreasing), keep slacks list; feasibility check on sorted slacks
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


def box(G):
    """all D with 0 <= D_p <= G_p, D != 0, as dict"""
    ps = sorted(G)
    for t in itertools.product(*[range(G[p] + 1) for p in ps]):
        if any(t):
            yield {p: d for p, d in zip(ps, t) if d}


def cost_v(G, eS, h, L):
    """max over deficit vectors D of kv; G = dict (the shared part r, or prod T); eS = e_p(S)."""
    worst = 0
    for D in box(G):
        ps = sorted(D)
        k = kv(tuple((p, D[p]) for p in ps), tuple(eS[p] - D[p] for p in ps), max(h, 0), L)
        if k > worst:
            worst = k
    return worst


def kap_zk(G, h, L):
    if not G:
        return 0
    ps = sorted(G)
    return kv(tuple((p, G[p]) for p in ps), tuple(0 for _ in ps), max(h, 0), L, True)


def dp(A, L, peels=(2, 3, 4), mode='zv', base=True):
    """mode 'zi': Theorem ZI / ZI4 (ZK steps, W' peels);  mode 'zv': ZV steps and PV peels (and also ZK/W', which
    ZV/PV dominate, kept as a cross-check)."""
    n = len(A)
    fa = [fac(a) for a in A]
    H = {0: 0}
    for mask in range(1, 1 << n):
        idx = [i for i in range(n) if mask >> i & 1]
        m = len(idx)
        best = GB[m] if (base and m in GB) else INF
        eS = mul([fa[i] for i in idx])
        for i in idx:
            rest = mask & ~(1 << i)
            r = {p: e for p, e in fa[i].items() if any(A[j] % p == 0 for j in idx if j != i)}
            hr = H[rest]
            c = max(1, kap_zk(r, hr, L))
            if mode == 'zv' and c > 1:
                c = min(c, max(1, cost_v(r, eS, hr, L)))
            best = min(best, hr + c)
        for t in peels:
            if t >= m:
                continue
            for T in itertools.combinations(idx, t):
                rest = mask
                for i in T:
                    rest &= ~(1 << i)
                G = mul([fa[i] for i in T])
                hr = H[rest]
                if hr + 1 >= best:
                    continue
                c = kap_zk(G, hr, L)
                if mode == 'zv' and hr + c >= best:
                    c = min(c, cost_v(G, eS, hr, L))
                best = min(best, hr + c)
        H[mask] = best
    return H


def read_sets(fn):
    op = gzip.open if fn.endswith('.gz') else open
    out = []
    with op(fn, 'rt') as fh:
        for line in fh:
            if line.startswith('SET'):
                out.append(tuple(int(x) for x in line.split()[1:]))
    return out


def mode_zv(fn, peels, limit=None, step=1):
    sets = read_sets(fn)[::step]
    if limit:
        sets = sets[:limit]
    full = 127
    st = Counter()
    t0 = time.time()
    for A in sets:
        L = max(A)
        Hv = dp(A, L, peels, 'zv')[full]
        st[Hv] += 1
        print('ZV', L, ' '.join(map(str, A)), 'H', Hv)
    print('# summary sets', len(sets), 'H histogram', sorted(st.items()), 'time %.1f s' % (time.time() - t0))


# ------------- brute force against exact h (R40's exact checker, imported unmodified) -------------
def mode_brute(seed, nsets, llo, lhi, nwin, nlo, nhi, style):
    sys.path.insert(0, __file__.rsplit('/', 1)[0])
    import r40_check_claude as R
    rng = random.Random(seed)
    st = Counter()
    t0 = time.time()
    for _ in range(nsets):
        L = rng.randint(llo, lhi)
        n = rng.randint(nlo, nhi)
        A = gen(rng, L, n, style, R)
        if A is None:
            continue
        A = tuple(sorted(A))
        n = len(A)
        wins = [R.adv_x(rng, A, L) if k % 2 else rng.randint(0, 10 ** 6) for k in range(nwin)]
        rows(A, L, wins, st, R)
    print('# brute seed %d sets %d L %d..%d nwin %d n %d..%d style %s: %s  (%.1f s)' % (
        seed, nsets, llo, lhi, nwin, nlo, nhi, style, dict(sorted(st.items())), time.time() - t0))


def rows(A, L, wins, st, R, tmax=7):
    n = len(A)
    fa = [fac(a) for a in A]
    Hzv = dp(A, L, (2, 3, 4), 'zv')[(1 << n) - 1]
    Hzvnb = dp(A, L, (2, 3, 4), 'zv', base=False)[(1 << n) - 1]
    for x in wins:
        h = R.all_h(list(A), x, L)
        st['windows'] += 1
        for mask in range(1, 1 << n):
            idx = [i for i in range(n) if mask >> i & 1]
            eS = mul([fa[i] for i in idx])
            m = len(idx)
            for i in idx:
                rest = mask & ~(1 << i)
                r = {p: e for p, e in fa[i].items() if any(A[j] % p == 0 for j in idx if j != i)}
                hr = h[rest]
                cv = max(1, cost_v(r, eS, hr, L))
                cz = max(1, kap_zk(r, hr, L))
                st['ZV'] += 1
                if cv < cz:
                    st['ZV_gain'] += 1
                if h[mask] > hr + cv:
                    st['ZV_VIOL'] += 1
                    if st['ZV_VIOL'] <= 5:
                        print('ZV VIOLATION', A, L, x, [A[k] for k in idx], A[i], h[mask], hr, cv)
                elif h[mask] == hr + cv and cv < cz:
                    st['ZV_tight_gain'] += 1
                # control N1: drop the 'min(h, .)' valuation bound's floor (use E_p + 1 instead of E_p)
                cc = max(1, cost_ctrl(r, eS, hr, L))
                if h[mask] > hr + cc:
                    st['CTRL1_fail'] += 1
                # control N2: only the full deficit vector D = v(r) (no max over D)
                c2 = max(1, cost_full_only(r, eS, hr, L))
                if h[mask] > hr + c2:
                    st['CTRL2_fail'] += 1
                # control N3: one extra unit of slack (floor(L/q) >= min(h, E) + i - 1)
                c3 = max(1, cost_off(r, eS, hr, L))
                if h[mask] > hr + c3:
                    st['CTRL3_fail'] += 1
            for t in range(2, m):
                for T in itertools.combinations(idx, t):
                    rest = mask
                    for i in T:
                        rest &= ~(1 << i)
                    G = mul([fa[i] for i in T])
                    hr = h[rest]
                    cv = cost_v(G, eS, hr, L)
                    st['PV%d' % min(t, 5)] += 1
                    if h[mask] > hr + cv:
                        st['PV_VIOL'] += 1
                        if st['PV_VIOL'] <= 5:
                            print('PV VIOLATION', A, L, x, [A[k] for k in idx], [A[k] for k in T], h[mask], hr, cv)
                    elif h[mask] == hr + cv and cv < kap_zk(G, hr, L):
                        st['PV_tight_gain'] += 1
                    if cv < kap_zk(G, hr, L):
                        st['PV_gain'] += 1
        for nm, HH in (('DPzv', Hzv), ('DPzv_nobase', Hzvnb)):
            st[nm] += 1
            if h[(1 << n) - 1] > HH:
                st[nm + '_VIOL'] += 1
                print('DP VIOLATION', nm, A, L, x, h[(1 << n) - 1], HH)
            elif h[(1 << n) - 1] == HH:
                st[nm + '_tight'] += 1


def mode_exh(lmin, lmax, nlo, nhi, xmax, tmax):
    """every A with max A = L, nlo <= |A| <= nhi, every offset x < min(xmax, prod A)"""
    sys.path.insert(0, __file__.rsplit('/', 1)[0])
    import r40_check_claude as R
    st = Counter()
    t0 = time.time()
    for L in range(lmin, lmax + 1):
        for n in range(nlo, nhi + 1):
            for rest in itertools.combinations(range(2, L), n - 1):
                A = rest + (L,)
                P = 1
                for a in A:
                    P *= a
                rows(A, L, list(range(min(xmax, P))), st, R, tmax)
                st['sets'] += 1
    print('# exh L %d..%d n %d..%d x < %d tmax %d: %s  (%.1f s)' % (
        lmin, lmax, nlo, nhi, xmax, tmax, dict(sorted(st.items())), time.time() - t0))


def cost_ctrl(G, eS, h, L):
    worst = 0
    for D in box(G):
        ps = sorted(D)
        k = kv(tuple((p, D[p]) for p in ps), tuple(eS[p] - D[p] + 1 for p in ps), max(h, 0), L)
        worst = max(worst, k)
    return worst


def cost_off(G, eS, h, L):
    worst = 0
    for D in box(G):
        ps = sorted(D)
        k = kv(tuple((p, D[p]) for p in ps), tuple(eS[p] - D[p] for p in ps), max(h, 0), L, False, 1)
        worst = max(worst, k)
    return worst


def cost_full_only(G, eS, h, L):
    if not G:
        return 0
    ps = sorted(G)
    return kv(tuple((p, G[p]) for p in ps), tuple(eS[p] - G[p] for p in ps), max(h, 0), L)


def gen(rng, L, n, style, R):
    if style == 'pq':
        # two-unit sets: products of two primes from a band around sqrt(L), small cofactors 1..4, max A = L
        import math
        s = math.isqrt(L)
        band = [p for p in range(max(2, s // 3), 2 * s + 2) if R.isprime(p)]
        cand = set()
        for p in band:
            for q in band:
                if q < p:
                    continue
                for c in (1, 1, 1, 2, 2, 3, 4):
                    v = c * p * q
                    if v <= L:
                        cand.add(v)
        cand = sorted(cand)
        if len(cand) < n:
            return None
        A = set(rng.sample(cand, n - 1)) | {max(cand)}
        if len(A) < n:
            A = set(rng.sample(cand, n))
        return A
    return set(R.gen_set(rng, L, n, style))


if __name__ == '__main__':
    md = sys.argv[1]
    if md == 'zv':
        peels = tuple(int(c) for c in sys.argv[3] if c != "0") if len(sys.argv) > 3 else (2, 3, 4)
        lim = int(sys.argv[4]) if len(sys.argv) > 4 else None
        step = int(sys.argv[5]) if len(sys.argv) > 5 else 1
        mode_zv(sys.argv[2], peels, lim, step)
    elif md == 'exh':
        a = [int(v) for v in sys.argv[2:8]]
        mode_exh(*a)
    elif md == 'brute':
        a = sys.argv[2:]
        mode_brute(int(a[0]), int(a[1]), int(a[2]), int(a[3]), int(a[4]), int(a[5]), int(a[6]), a[7])
    else:
        print(__doc__)
