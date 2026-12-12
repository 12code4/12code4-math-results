#!/usr/bin/env python3
"""r52_lib_claude.py -- referee R52 (Claude Opus 5.5 agent, 2026-11-28): independent re-implementation, from the
statements in notes/g7-partb-lane3-2026-11-claude.md (Lemma ZV, Lemma PV, Theorem ZV) and
notes/g7-partb-setlemma-2026-11-claude.md (Lemma ZK, W' packing), written before reading l3_zv_claude.py's
search code in detail and sharing no code with it.  stdlib only.

Objects (window I of length L, S a set of distinct integers in [2, L]):
  exact_h_all(A, xs)      exact h(S, I_x) for every subset S of A (bitmask), window I_x = {x+1, ..., x+L}, by a
                          0/1 knapsack over capped valuation vectors (one state per capped vector, min count).
  wp_kappa(Gv, h, L)      W' kappa: least s + m with G | q_1..q_s p_1..p_m, q composite, sorted descending,
                          q_(i) <= L/(h+i)  <=>  floor(L/q_(i)) >= h + i.  Pieces WLOG divide G (exact cover).
  kv(Gv, Ev, h, L, slack_off)  kappa^V: least s + Omega(G/prod q) over lists of composite q with prod q | G and,
                          sorted by slack sigma(q) = floor(L/q) - min(h, min_p floor(E_p / v_p(q))) ascending,
                          sigma_(i) >= i.  slack_off = +1 is the negative control.
  zv_cost(S-data, a, H)   c^V = max(1, max_{0 != D <= v(r)} kv(G_D, e(S) - D, H, L))
  pv_cost(S-data, T, H)   c^PV = max_{0 != D <= v(prod T)} kv(G_D, e(S) - D, H, L)
  dp(A, L, ...)           Theorem ZV DP with ZK, ZV, W' peels, PV peels (|T| in peels), optional base g(|S|).
"""
import itertools
from functools import lru_cache

G_BASE = {1: 1, 2: 2, 3: 4, 4: 5, 5: 6, 6: 8}


def factor(n):
    out = {}
    p = 2
    while p * p <= n:
        while n % p == 0:
            out[p] = out.get(p, 0) + 1
            n //= p
        p += 1
    if n > 1:
        out[n] = out.get(n, 0) + 1
    return out


def vp(t, p):
    v = 0
    while t % p == 0:
        t //= p
        v += 1
    return v


# ---------------------------------------------------------------- exact h on a window
def exact_h_all(A, x, L):
    """dict mask -> exact h(S, {x+1..x+L}) for every nonempty subset S of A (S given by bitmask over A's order).
    Knapsack per subset over capped demand vectors.  Returns None for a subset if infeasible (cannot happen when
    L >= max A, by (K))."""
    n = len(A)
    fa = [factor(a) for a in A]
    win = list(range(x + 1, x + L + 1))
    res = {0: 0}
    for mask in range(1, 1 << n):
        e = {}
        for i in range(n):
            if mask >> i & 1:
                for p, k in fa[i].items():
                    e[p] = e.get(p, 0) + k
        ps = sorted(e)
        target = tuple(e[p] for p in ps)
        # supplies of window elements, capped; drop zero supplies
        sup = []
        for t in win:
            s = tuple(min(vp(t, p), e[p]) for p in ps)
            if any(s):
                sup.append(s)
        # BFS by number of elements used: layer k = set of reachable capped vectors with k elements
        start = tuple(0 for _ in ps)
        if start == target:
            res[mask] = 0
            continue
        # 0/1 knapsack: best[state] = min count; process items one at a time
        best = {start: 0}
        for s in sup:
            new = dict(best)
            for st, c in best.items():
                nt = tuple(min(st[j] + s[j], target[j]) for j in range(len(ps)))
                if new.get(nt, 10 ** 9) > c + 1:
                    new[nt] = c + 1
            best = new
        res[mask] = best.get(target)
    return res


# ---------------------------------------------------------------- packings
def _comp_divisors(Gv):
    """all divisors of G (as exponent tuples over Gv's prime order) with Omega >= 2; Gv = tuple of (p, D_p)"""
    ranges = [range(d + 1) for _, d in Gv]
    out = []
    for ex in itertools.product(*ranges):
        if sum(ex) >= 2:
            q = 1
            for (p, _), k in zip(Gv, ex):
                q *= p ** k
            out.append((ex, q))
    return out


@lru_cache(maxsize=None)
def kv(Gv, Ev, h, L, slack_off=0, zk=False):
    """kappa^V (zk=False) or W' kappa (zk=True: count cap c = h).  Gv: tuple (p, D_p >= 1), Ev: tuple E_p."""
    if not Gv:
        return 0
    D = tuple(d for _, d in Gv)
    total = sum(D)
    cands = []
    for ex, q in _comp_divisors(Gv):
        if q > L:
            continue
        if zk:
            c = h
        else:
            c = min([h] + [Ev[j] // ex[j] for j in range(len(D)) if ex[j]])
        sig = L // q - c + slack_off
        if sig >= 1:
            cands.append((ex, sig))
    # order candidates by Omega descending (a heuristic for early good bounds only)
    cands.sort(key=lambda t: -sum(t[0]))
    best = [total]

    def feasible(sl):
        s = sorted(sl)
        return all(s[i] >= i + 1 for i in range(len(s)))

    def go(k0, rem, sl):
        cost = len(sl) + sum(rem)
        if cost < best[0]:
            best[0] = cost
        # lower bound for any extension with one more piece: len(sl)+1
        if len(sl) + 1 >= best[0]:
            return
        for k in range(k0, len(cands)):
            ex, sig = cands[k]
            if all(ex[j] <= rem[j] for j in range(len(rem))):
                ns = sl + [sig]
                if feasible(ns):
                    go(k, tuple(rem[j] - ex[j] for j in range(len(rem))), ns)
    go(0, D, [])
    return best[0]


def wp_kappa(G, h, L):
    """W' kappa of the integer with factorisation dict G"""
    ps = sorted(G)
    return kv(tuple((p, G[p]) for p in ps), tuple(0 for _ in ps), h, L, 0, True)


def box_max_kv(Gfull, eS, H, L, slack_off=0, fullD_only=False):
    """max over 0 != D <= v(Gfull) of kv(G_D, e(S) - D, H, L)"""
    ps = sorted(Gfull)
    worst = 0
    rngs = [range(Gfull[p] + 1) for p in ps]
    for t in itertools.product(*rngs):
        if not any(t):
            continue
        if fullD_only and any(t[j] != Gfull[ps[j]] for j in range(len(ps))):
            continue
        Gv = tuple((ps[j], t[j]) for j in range(len(ps)) if t[j])
        Ev = tuple(eS[ps[j]] - t[j] for j in range(len(ps)) if t[j])
        k = kv(Gv, Ev, H, L, slack_off)
        if k > worst:
            worst = k
    return worst


def shared_part(fa, idx, i):
    """factorisation dict of r_S(a_i), S = idx"""
    return {p: k for p, k in fa[i].items() if any(p in fa[j] for j in idx if j != i)}


def e_of(fa, idx):
    e = {}
    for i in idx:
        for p, k in fa[i].items():
            e[p] = e.get(p, 0) + k
    return e


def zv_cost(fa, idx, i, H, L, slack_off=0, fullD_only=False):
    r = shared_part(fa, idx, i)
    if not r:
        return 1
    return max(1, box_max_kv(r, e_of(fa, idx), H, L, slack_off, fullD_only))


def pv_cost(fa, idx, T, H, L, slack_off=0, fullD_only=False):
    G = e_of(fa, T)
    return box_max_kv(G, e_of(fa, idx), H, L, slack_off, fullD_only)


def zk_cost(fa, idx, i, H, L):
    return max(1, wp_kappa(shared_part(fa, idx, i), H, L))


def dp(A, L, peels=(2, 3, 4), base=True, use_zv=True):
    """Theorem ZV DP.  Returns dict mask -> H(S)."""
    n = len(A)
    fa = [factor(a) for a in A]
    H = {0: 0}
    for mask in range(1, 1 << n):
        idx = [i for i in range(n) if mask >> i & 1]
        m = len(idx)
        best = G_BASE[m] if (base and m in G_BASE) else 10 ** 6
        for i in idx:
            hr = H[mask & ~(1 << i)]
            c = zk_cost(fa, idx, i, hr, L)
            if use_zv:
                c = min(c, zv_cost(fa, idx, i, hr, L))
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
                c = wp_kappa(e_of(fa, T), hr, L)
                if use_zv:
                    c = min(c, pv_cost(fa, idx, T, hr, L))
                best = min(best, hr + c)
        H[mask] = best
    return H
