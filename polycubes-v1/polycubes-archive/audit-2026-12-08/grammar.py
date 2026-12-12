"""Independent re-derivation (audit 2026-12-08) of the breadth-first-tree grammars of the
polycubes draft. Written from the paper text only; imports no lab code.

Directions: index 2k -> +e_{k+1}, 2k+1 -> -e_{k+1}  (same order as the archived certificates,
so that type keys can be compared).

A family is described relative to its head u placed at the origin:
  K      : sorted list of direction indices of u's children (cells DIR[y])
  E      : set of pairs (a, b) = grandchild DIR[a] + DIR[b] in earlier families
  current family y with earlier grandchildren y + t' (t' in tprev)
The allowed set of a grandchild g = y + t is {h : g + h not in N[P(g)]}, P(g) per rule:
  'window' : P = {0, y} u ch(u) u all grandchildren queued before g   (Lemma window)
  'N'      : P = {0, y} u ch(u) u earlier grandchildren in family y u {y' + y : y' < y, y in K_{y'}}
  'N1'     : as N, but y' only the sibling queued immediately before y.
Root rule: a child y of the root gets allowed set {h : y + h not in N[{0} u {y' : y' < y}]}.
"""
from functools import lru_cache


def dirs(d):
    D = []
    for k in range(d):
        v = [0] * d; v[k] = 1; D.append(tuple(v))
        v = [0] * d; v[k] = -1; D.append(tuple(v))
    return D


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def l1(a, b):
    return sum(abs(x - y) for x, y in zip(a, b))


def allowed_mask(D, g, P):
    """mask of h with g+h not in closed neighbourhood of P."""
    m = 0
    for i, h in enumerate(D):
        c = add(g, h)
        bad = False
        for p in P:
            if l1(c, p) <= 1:
                bad = True
                break
        if not bad:
            m |= 1 << i
    return m


def p_cells(D, rule, K, yi, tprev, E):
    """P(g) for g = D[yi] + D[t] (t not needed: P depends only on what is queued before g).
    K: list of child direction indices of u (in queue order); yi: index (direction) of the
    current child; tprev: earlier children directions of D[yi]; E: earlier-family pairs."""
    zero = tuple([0] * len(D[0]))
    y = D[yi]
    P = {zero, y}
    for k in K:
        P.add(D[k])
    for t in tprev:
        P.add(add(y, D[t]))
    if rule == 'window':
        for (a, b) in E:
            P.add(add(D[a], D[b]))
    elif rule in ('N', 'N1'):
        pos = K.index(yi)
        prev = K[pos - 1] if pos > 0 else None
        for (a, b) in E:
            if b != yi:
                continue
            if rule == 'N1' and a != prev:
                continue
            assert K.index(a) < pos
            P.add(add(D[a], D[b]))
    else:
        raise ValueError(rule)
    return P


def root_allowed(D, K):
    zero = tuple([0] * len(D[0]))
    out = []
    for i, y in enumerate(K):
        P = [zero] + [D[k] for k in K[:i]]
        out.append(allowed_mask(D, D[y], P))
    return tuple(out)


def bits(m):
    out = []
    i = 0
    while m:
        if m & 1:
            out.append(i)
        m >>= 1; i += 1
    return out


def family_allowed(D, rule, K, Kchildren):
    """Full (unfiltered) computation for a whole family: K list of child dirs of u,
    Kchildren[y] = list of child dirs of u+D[y]. Returns dict (y, t) -> allowed mask of
    the grandchild u + D[y] + D[t]."""
    E = set()
    out = {}
    for y in K:
        tprev = []
        for t in Kchildren.get(y, []):
            P = p_cells(D, rule, K, y, tprev, E)
            out[(y, t)] = allowed_mask(D, add(D[y], D[t]), P)
            tprev.append(t)
        for t in Kchildren.get(y, []):
            E.add((y, t))
    return out
