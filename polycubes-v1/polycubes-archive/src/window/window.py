"""Radius-3 'window' grammar for fixed polycubes (cousin rules).  Lead's implementation, 2026-12-07.

Canonical BFS (Step 1 of notes/theorem-all-d.md): root = lex-least cell, directions in a fixed order D,
a processed cell decides all its undecided neighbours, accepted ones are queued in order D.

Window lemma: for a non-root node x with parent w and grandparent v, every cell of
  P(x) = {v, w} U {children of v} U {grandchildren of v queued before x}
is processed before x.  Hence x's children lie in
  S(x) = { z : x+z is not in, and not adjacent to, any cell of P(x) }.
(For a child x of the root r, P(x) = {r} U {earlier children of r}.)

State of a node w (enough to compute the slot sets of its children once w's own child set C is fixed):
  (S, ex) with S = slot set (bitmask),
  ex = tuple over y in S of bitmask of directions z excluded for the child w+y by cells of the
       window that are NOT w's own children (i.e. v and earlier cousins).  The sibling part is added
       once C is known.
"""
import itertools, os
RULES = os.environ.get('WINDOW_RULES', 'full')   # 'full' or 'N' (a relaxation: fewer blocked directions, still valid)
from functools import lru_cache

class Geo:
    def __init__(self, d, kind='A'):
        self.d = d; n = self.n = 2*d
        if kind == 'A':
            L = [(a, s) for a in range(d) for s in (1, -1)]
        else:
            L = [(a, 1) for a in range(d)] + [(a, -1) for a in range(d)]
        self.vec = []
        for a, s in L:
            v = [0]*d; v[a] = s; self.vec.append(tuple(v))
        self.idx = {v: i for i, v in enumerate(self.vec)}
        self.neg = [self.idx[tuple(-c for c in v)] for v in self.vec]
        self.full = (1 << n) - 1

    def add(self, *vs):
        return tuple(map(sum, zip(*vs)))

    def near(self, cell, P):
        """True iff cell is in P or adjacent to a cell of P (P: set of tuples)."""
        if cell in P: return True
        return any(self.add(cell, u) in P for u in self.vec)

    def excl_mask(self, base, P):
        """bitmask of z with base+z in N[P]."""
        m = 0
        for z, u in enumerate(self.vec):
            if self.near(self.add(base, u), P): m |= 1 << z
        return m

def bits(m):
    i = 0
    while m:
        if m & 1: yield i
        m >>= 1; i += 1

def root_state(G):
    return (G.full, tuple(0 for _ in range(G.n)))

def children(G, state, C, Csets):
    """state of w, its child set C (bitmask, subset of S), Csets = list of child sets of w's children
    (in queue order; only those of children EARLIER than the one being built are used).
    Returns list of child states in queue order.  Coordinates relative to w = origin."""
    S, ex = state
    Sl = list(bits(S)); exd = dict(zip(Sl, ex))
    zero = tuple([0]*G.d)
    Cl = [y for y in Sl if C >> y & 1]
    out = []
    for i, y in enumerate(Cl):
        x = G.vec[y]
        # slot set of x: exclude parent, ex from w's window, earlier siblings (cells w+y' adjacent)
        P = {zero} | {G.vec[yp] for yp in Cl[:i]}
        Sx = G.full & ~G.excl_mask(x, P) & ~exd[y]
        # ex for x's children: window of x's children = {w, x} U children of w U grandchildren of w queued
        # before the child; the non-sibling part = w, children of w (harmless), children of earlier siblings of x
        Pw = {zero} | {G.vec[yp] for yp in Cl}
        for j, yp in enumerate(Cl[:i]):
            for t in bits(Csets[j]):
                if RULES == 'N' and t != y: continue   # relaxation: keep only cousins adjacent to x
                Pw.add(G.add(G.vec[yp], G.vec[t]))
        exx = []
        for t in bits(Sx):
            base = G.add(x, G.vec[t])
            exx.append(G.excl_mask(base, Pw))
        out.append((Sx, tuple(exx)))
    return out
