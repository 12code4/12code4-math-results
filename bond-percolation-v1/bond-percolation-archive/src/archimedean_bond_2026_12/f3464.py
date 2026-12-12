"""Fast (float) unit laws and generator crit for the (3,4,6,4) search; the exact versions in
l3464.py are used for certification.  (Claude, 2026-12-07)"""
from itertools import product
from l3464 import UF, rgs, unit_edges, unit_terminals
import math

Z0 = (0, 0)
def _lat_poly():
    terms = unit_terminals(Z0); E = unit_edges(Z0); m = len(E)
    C = {}
    for st in product((0, 1), repeat=m):
        uf = UF()
        for (a, b), s in zip(E, st):
            if s: uf.u(a, b)
        k = rgs([uf.f(t) for t in terms]); n = sum(st)
        C.setdefault(k, [0] * (m + 1))[n] += 1
    return C, m
LATC, LATM = _lat_poly()

def lat_law(p):
    return {k: sum(c * p**n * (1 - p)**(LATM - n) for n, c in enumerate(v)) for k, v in LATC.items()}

def blaw(terms, edges):
    law = {}
    for st in product((0, 1), repeat=len(edges)):
        w = 1.0; uf = UF()
        for (a, b, q), s in zip(edges, st):
            w *= q if s else 1 - q
            if s: uf.u(a, b)
        if w == 0: continue
        k = rgs([uf.f(t) for t in terms]); law[k] = law.get(k, 0) + w
    return law

def side(t, s, y, r):
    return blaw(["a1", "a2", "Z"], [("a1", "a2", t), ("a1", "b1", s), ("a2", "b2", s),
                                    ("b1", "b2", y), ("b1", "Z", r), ("b2", "Z", r)])

def glue(pieces, tls, out):
    law = {}
    for combo in product(*[list(x.items()) for x in pieces]):
        w = 1.0; uf = UF()
        for (part, pr), tl in zip(combo, tls):
            w *= pr; first = {}
            for lab, v in zip(part, tl):
                if lab in first: uf.u(first[lab], v)
                else: first[lab] = v
        k = rgs([uf.f(v) for v in out]); law[k] = law.get(k, 0) + w
    return law

def ref_law(t, s, y, r):
    sl = side(t, s, y, r)
    T = list(range(6))
    return glue([sl] * 3, [[0, 1, "Z"], [2, 3, "Z"], [4, 5, "Z"]], T)

def crit(t, s, y, r):
    sl = side(0.0, s, y, r)
    tri = blaw([0, 1, 2], [(0, 1, t), (1, 2, t), (0, 2, t)])
    L = glue([tri, sl, sl, sl], [[0, 1, 2], [0, 1, "Z0"], [1, 2, "Z1"], [2, 0, "Z2"]], ["Z0", "Z1", "Z2"])
    return L.get((0, 0, 0), 0) - L.get((0, 1, 2), 0)
