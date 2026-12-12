"""Independent referee check (no lab imports) of (4,8^2) vs the decorated wedge-T reference:
crit of the wedge generator by brute force (all certificate parameter vectors), and the exact
B2x2 certificates by brute-force unit laws + exhaustive gluing of the 4 unit partitions,
dominance by exact max-flow on the full partition lattice Pi(8)."""
import sys, time, itertools
from fractions import Fraction as F
import networkx as nx

sys.stdout.reconfigure(encoding="utf-8")
T0 = time.time()


def find(par, x):
    while par[x] != x:
        par[x] = par[par[x]]
        x = par[x]
    return x


def comps(vertices, edges):
    par = {v: v for v in vertices}
    for u, v in edges:
        a, b = find(par, u), find(par, v)
        if a != b:
            par[a] = b
    return {v: find(par, v) for v in vertices}


def canon(labels):
    first, out = {}, []
    for i, b in enumerate(labels):
        first.setdefault(b, i)
        out.append(first[b])
    return tuple(out)


def brute_law(edges, classes, params, terms):
    """exact law {partition RGS over terms: Fraction}."""
    V = sorted({x for e in edges for x in e} | set(terms), key=str)
    out = {}
    for bits in range(1 << len(edges)):
        w = F(1)
        op = []
        for k, (e, c) in enumerate(zip(edges, classes)):
            if bits >> k & 1:
                w *= params[c]; op.append(e)
            else:
                w *= 1 - params[c]
        lab = comps(V, op)
        key = canon([lab[t] for t in terms])
        out[key] = out.get(key, 0) + w
    assert sum(out.values()) == 1
    return out


# ---- wedge generator: A=centre(0,0), B=centre(1,0), C=centre(0,1)
GEN = [("A", "E"), ("A", "N"), ("W1", "B"), ("S1", "C"), ("E", "W1"), ("N", "S1"), ("E", "N")]
GENC = [0, 0, 1, 1, 2, 2, 3]          # r1, r2, b, y


def crit(th):
    L = brute_law(GEN, GENC, th, ["A", "B", "C"])
    return L.get((0, 0, 0), 0) - L.get((0, 1, 2), 0)


def crit_formula(th):
    r1, r2, b, y = th
    return (2 * b * r1 * r2 - 1) + y * b * r2 * (1 - r1) * (b * r2 * (1 - r1) + 2 * r1)


import random
random.seed(1)
for _ in range(20):
    th = [F(random.randint(0, 97), 97) for _ in range(4)]
    assert crit(th) == crit_formula(th)
print("wedge crit == note's closed form on 20 random rational points")
# Z^2 (y=0, r1=r2=1): crit = 2b-1 -> Kesten
assert crit([F(1), F(1), F(1, 3), F(0)]) == 2 * F(1, 3) - 1

CERTS = {
    "B2x2 lower": (F(6535541, 10**7), (F(695753463017, 10**12), F(11269, 12800), F(31, 40), F(39, 256)), "lower"),
    "B2x2 upper": (F(693017, 10**6), (F(353931042023, 5 * 10**11), F(2729, 3200), F(1201, 1600), F(4003, 12800)), "upper"),
    "B3x3 lower": (F(6542313, 10**7), (F(465814580301, 5 * 10**11), F(2801, 3200), F(1943, 3200), F(901, 6400)), "lower"),
    "B3x3 upper": (F(6862401, 10**7), (F(799105218153, 10**12), F(217, 256), F(8823, 12800), F(4207, 12800)), "upper"),
}
for k, (p, th, kind) in CERTS.items():
    c = crit(th)
    ok = (c < 0) if kind == "lower" else (c > 0)
    print("%s: crit = %+.4e -> %s" % (k, float(c), "OK" if ok else "WRONG SIGN"))


# ---- units
def q(i, j, k):
    return ("q", i, j, "ENWS"[k])


def unit_G(i, j):
    sq = [(q(i, j, k), q(i, j, (k + 1) % 4)) for k in range(4)]
    br = [(q(i, j, 0), q(i + 1, j, 2)), (q(i, j, 1), q(i, j + 1, 3))]
    return sq + br, [0] * 6


def unit_R(i, j):
    c = ("c", i, j)
    arms = [(c, q(i, j, k)) for k in range(4)]
    br = [(q(i, j, 0), q(i + 1, j, 2)), (q(i, j, 1), q(i, j + 1, 3))]
    side = [(q(i, j, 0), q(i, j, 1))]
    return arms + br + side, [0, 0, 1, 1, 2, 2, 3]


def tips(i, j):
    return [q(i, j, 2), q(i, j, 3), q(i + 1, j, 2), q(i, j + 1, 3)]


UNITS = [(0, 0), (1, 0), (0, 1), (1, 1)]
alltips = sorted({t for u in UNITS for t in tips(*u)}, key=str)
cnt = {t: sum(t in tips(*u) for u in UNITS) for t in alltips}
BOUND = [t for t in alltips if cnt[t] == 1]
assert len(BOUND) == 8
# translate check: B2x2 translates by (2,0),(0,2) are edge-disjoint and share only BOUND vertices
def region_edges(kind, dx, dy):
    E = []
    for (i, j) in UNITS:
        E += (unit_G if kind == "G" else unit_R)(i + dx, j + dy)[0]
    return E
for kind in "GR":
    base = set(map(frozenset, region_edges(kind, 0, 0)))
    bv = {x for e in base for x in e}
    for dx, dy in [(2, 0), (-2, 0), (0, 2), (0, -2), (2, 2), (2, -2), (-2, 2), (-2, -2)]:
        oth = set(map(frozenset, region_edges(kind, dx, dy)))
        assert not (base & oth)
        shared = bv & {x for e in oth for x in e}
        assert shared <= set(BOUND), (kind, shared)
print("tiling: edge-disjoint translates, shared vertices within the 8 boundary vertices (G and R)")


def region_law(kind, params):
    ulaws = []
    for (i, j) in UNITS:
        E, C = (unit_G if kind == "G" else unit_R)(i, j)
        pr = [params[0]] if kind == "G" else params
        L = brute_law(E, C, pr, tips(i, j))
        ulaws.append(list(L.items()))
    out = {}
    for combo in itertools.product(*ulaws):
        w = F(1)
        par = {t: t for t in alltips}
        for (i, j), (part, pw) in zip(UNITS, combo):
            w *= pw
            T = tips(i, j)
            for a in range(4):
                b = part[a]
                if b != a:
                    x, y = find(par, T[a]), find(par, T[b])
                    if x != y:
                        par[x] = y
        key = canon([find(par, t) for t in BOUND])
        out[key] = out.get(key, 0) + w
    assert sum(out.values()) == 1
    return out


def set_partitions(n):
    def rec(i, cur, mx):
        if i == n:
            yield tuple(cur); return
        for b in range(mx + 2):
            cur.append(b); yield from rec(i + 1, cur, max(mx, b)); cur.pop()
    yield from rec(0, [], -1)


def min_upset(w, n):
    """min over up-sets of Pi(n) of sum w (w: dict partition->Fraction), exact."""
    parts = [canon(p) for p in set_partitions(n)]
    D = 1
    for v in w.values():
        D = D * v.denominator // __import__("math").gcd(D, v.denominator)
    W = {p: int(w.get(p, 0) * D) for p in parts}
    assert sum(W.values()) == 0
    G = nx.DiGraph()
    pos = 0
    for p in parts:
        c = -W[p]
        if c > 0:
            G.add_edge("s", p, capacity=c); pos += c
        elif c < 0:
            G.add_edge(p, "t", capacity=-c)
        for a, b in itertools.combinations(sorted(set(p)), 2):
            G.add_edge(p, canon(tuple(a if x == b else x for x in p)))
    fv, _ = nx.maximum_flow(G, "s", "t")
    return F(fv - pos, D)


for k in ["B2x2 lower", "B2x2 upper"]:
    p, th, kind = CERTS[k]
    P = region_law("G", [p])
    Q = region_law("R", list(th))
    w = {x: (Q.get(x, 0) - P.get(x, 0)) if kind == "lower" else (P.get(x, 0) - Q.get(x, 0))
         for x in set(P) | set(Q)}
    m = min_upset(w, 8)
    print("%s p*=%s: %d/%d realised partitions; min_U = %.3e -> %s  (%.1fs)" %
          (k, float(p), len(P), len(Q), float(m), "HOLDS" if m >= 0 else "FAILS", time.time() - T0))
    dp = F(1, 10**5) if kind == "lower" else -F(1, 10**5)
    P2 = region_law("G", [p + dp])
    w2 = {x: (Q.get(x, 0) - P2.get(x, 0)) if kind == "lower" else (P2.get(x, 0) - Q.get(x, 0))
          for x in set(P2) | set(Q)}
    print("   p*%+.0e with same theta: min_U = %.3e" % (float(dp), float(min_upset(w2, 8))))
print("total %.1fs" % (time.time() - T0))
