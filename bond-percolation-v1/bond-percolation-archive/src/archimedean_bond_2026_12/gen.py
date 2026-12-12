"""Exact 3-terminal generator laws by brute force over edge states (Fractions).
generator = (terminals (3 names), internal names, edges [(u, v, prob)])."""
from fractions import Fraction as F
from itertools import product

def gen_law(terms, edges):
    """Law over partitions of terms, keyed by RGS tuple."""
    law = {}
    for st in product((0, 1), repeat=len(edges)):
        w = F(1)
        par = {}
        def find(x):
            while par.get(x, x) != x: x = par[x]
            return x
        for (u, v, q), s in zip(edges, st):
            w *= q if s else 1 - q
            if s:
                ru, rv = find(u), find(v)
                if ru != rv: par[ru] = rv
        if w == 0: continue
        roots = [find(t) for t in terms]
        lab, rgs = {}, []
        for r in roots:
            if r not in lab: lab[r] = len(lab)
            rgs.append(lab[r])
        law[tuple(rgs)] = law.get(tuple(rgs), 0) + w
    return law

def crit_of(terms, edges):
    L = gen_law(terms, edges)
    return L.get((0, 0, 0), 0) - L.get((0, 1, 2), 0)

# U1 generator for (3^3,4^2): terminals A'=(i,2m-1), B'=(i+1,2m-1), C'=(i,2m+1); centre s=(i,2m)
def crit_U1(h1, c, y, v):
    return crit_of(["A", "B", "C"], [("A", "B", h1), ("A", "s", c), ("B", "s", y), ("s", "C", v)])

# L1: merged anisotropic triangular lattice
def crit_L1(h0, h1, c, y):
    H = 1 - (1 - h0) * (1 - h1)
    return crit_of(["A", "B", "C"], [("A", "B", H), ("A", "C", c), ("B", "C", y)])
