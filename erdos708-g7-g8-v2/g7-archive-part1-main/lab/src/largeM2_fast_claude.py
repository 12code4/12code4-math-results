#!/usr/bin/env python3
"""largeM2_fast_claude.py -- g(7), large-M lane 2 (Claude Opus 5.5 agent, 2026-11-28).  stdlib only.

Drop-in acceleration of src/largeM_types_claude.py (Entry 193).  Importing this module replaces
largeM_types_claude.kv by an equivalent function:

  * kv(G, E, h, zk) first builds the list of admissible pieces (ex, slack) exactly as before (divisors of G with
    >= 2 units, slack = floorM(d) - c, kept iff slack >= 1);
  * the expensive part, the search `rec` over multisets of pieces, depends only on D0 = exponents of G and on that
    list; its result is memoised on (D0, tuple(pieces)) in a dictionary that is NOT cleared when the floor oracle
    changes (the key contains everything the search reads).

The outer lru_cache on (G, E, h, zk) is kept and still cleared by set_oracle, exactly as in the original.  So every
value returned is the value the original kv returns.  Tested type by type against the original on all 100 692
Gamma_2 types with <= 4 cofactor elements (notes/g7-largeM2-2026-11-claude.md, section 2).
"""
import os, sys
from functools import lru_cache

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import largeM_types_claude as T

_REC = {}
STAT = {'rec_hit': 0, 'rec_miss': 0}


def _search(D0, pieces):
    n = len(D0)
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


@lru_cache(maxsize=None)
def kv(G, E, h, zk=False):
    ps = [p for p, _ in G]
    D0 = tuple(d for _, d in G)
    n = len(ps)
    divs = [()]
    for j in range(n):
        divs = [ex + (t,) for ex in divs for t in range(D0[j] + 1)]
    pieces = []
    floorM = T.floorM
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
    key = (D0, tuple(pieces))
    v = _REC.get(key)
    if v is None:
        STAT['rec_miss'] += 1
        v = _search(D0, pieces)
        if len(_REC) > 4_000_000:
            _REC.clear()
        _REC[key] = v
    else:
        STAT['rec_hit'] += 1
    return v


T.kv = kv
