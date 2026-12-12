#!/usr/bin/env python3
"""r49_kvmemo_claude.py -- referee R49 of the sigma1 = 8 extension in Entry 198 (Claude Opus 5.5 agent, 2026-11-28).

An exact cross-type memo around the lane's fast kv (src/largeM2_fast_claude.py, itself a tested equivalent of
src/largeM_types_claude.kv).  Import AFTER largeM2_fast_claude.  Nothing in the DP is changed: dp, cost_v, kap_zk,
staged, run_type and the piece construction / multiset search are the lane's code; only the cache key changes.

Why it is exact.  The lane's kv(G, E, h, zk) reads, besides its arguments, only floorM(ps, ex) for divisors ex of G
with >= 2 units, and floorM reads only ORACLE['s1'] and, for ex with exactly two band units, ORACLE['k'][(a, b)]
with (a, b) the sorted pair of band labels of ex: (a, b) with a < b both band labels of G, or (a, a) with
v_a(G) >= 2.  So kv's value is a function of (G, E, h, zk, s1, k restricted to those pairs), which is the key used
here.  The lane clears its lru_cache on every set_oracle (i.e. per floor vector); this memo is kept across types.

Mode R49_KVCHECK=1 additionally recomputes the lane's value on every call and raises on any difference.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import largeM_types_claude as T
import largeM2_fast_claude as F

_raw = F.kv.__wrapped__          # the lane's fast kv without its lru layer
_MEMO = {}
_PAIRS = {}
STAT = {'hit': 0, 'miss': 0, 'checked': 0}
CHECK = bool(os.environ.get('R49_KVCHECK'))
MAXMEMO = int(os.environ.get('R49_MAXMEMO', '3000000'))   # cache size only; values unaffected


def _pairs(G):
    pr = _PAIRS.get(G)
    if pr is None:
        band = [(p, d) for p, d in G if p < 0]
        pr = []
        for x in range(len(band)):
            a, da = band[x]
            if da >= 2:
                pr.append((a, a))
            for y in range(x + 1, len(band)):
                b = band[y][0]
                pr.append((min(a, b), max(a, b)))
        pr = tuple(sorted(pr))
        _PAIRS[G] = pr
    return pr


def kv(G, E, h, zk=False):
    K = T.ORACLE['k']
    key = (G, E, h, zk, T.ORACLE['s1'], tuple(K[p] for p in _pairs(G)))
    v = _MEMO.get(key)
    if v is None:
        STAT['miss'] += 1
        v = _raw(G, E, h, zk)
        if len(_MEMO) > MAXMEMO:
            _MEMO.clear()
        _MEMO[key] = v
    else:
        STAT['hit'] += 1
        if CHECK:
            w = _raw(G, E, h, zk)
            STAT['checked'] += 1
            if w != v:
                raise AssertionError('kvmemo mismatch %r %r %r %r: memo %d lane %d' % (G, E, h, zk, v, w))
    return v


kv.cache_clear = lambda: None     # set_oracle calls kv.cache_clear(); the memo key already holds the oracle values
T.kv = kv

# cost_v(G, eS, h) (the lane's function, unchanged) = max over 0 != t <= G of kv(D_t, (eS[p] - t_p), h); it reads
# eS only at the primes of G and the oracle only through kv, i.e. at the band pairs of G.  Same exact memo.
_raw_cost_v = T.cost_v
_CMEMO = {}


def cost_v(G, eS, h):
    gk = tuple(sorted(G.items()))
    K = T.ORACLE['k']
    key = (gk, tuple(eS[p] for p, _ in gk), h, T.ORACLE['s1'], tuple(K[p] for p in _pairs(gk)))
    v = _CMEMO.get(key)
    if v is None:
        STAT['cmiss'] = STAT.get('cmiss', 0) + 1
        v = _raw_cost_v(G, eS, h)
        if len(_CMEMO) > MAXMEMO:
            _CMEMO.clear()
        _CMEMO[key] = v
    else:
        STAT['chit'] = STAT.get('chit', 0) + 1
        if CHECK:
            w = _raw_cost_v(G, eS, h)
            if w != v:
                raise AssertionError('cost_v memo mismatch %r %r %r: memo %d lane %d' % (G, eS, h, v, w))
    return v


T.cost_v = cost_v
