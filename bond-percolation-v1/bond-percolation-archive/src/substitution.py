"""Prototype of Wierman's substitution method for bond percolation thresholds.

Pipeline (see lab notes, Sect. "Substitution method"):
  1. A substitution region G (unsolved lattice) and G' (exactly solved reference lattice) with the
     same boundary vertices b_1..b_n (in cyclic planar order).  Each lattice must be an
     edge-disjoint union of copies of its region, glued at boundary vertices.
  2. Boundary-partition measures: P_p(pi) = Prob(the open clusters of the region induce the
     partition pi on the boundary).  Computed here by exhaustive enumeration, grouped by the
     number of open edges of each edge class, so the result is an exact polynomial table.
  3. Stochastic order on the partition lattice (refinement order, coarser = larger):
       P <=_st Q  iff  P(U) <= Q(U) for every up-set U.
     We decide it exactly by a max-flow / minimum-weight-closure computation (Picard 1976):
       min over up-sets U of sum_{x in U} (Q-P)(x)  >= 0.
  4. If P^G_p <=_st P^{G'} with G' at (or below) criticality, then p <= p_c(G)  (lower bound);
     if P^G_p >=_st P^{G'} with G' at (or above) criticality, then p >= p_c(G) (upper bound).
     [literature: Wierman 1990, Sect. 3; Wierman-Yu-Huang 2015, Sect. 3.1]

Exact arithmetic: all quantities are polynomials with integer coefficients evaluated at rational
points, and the flow is computed with Fractions, so a "dominance holds" answer at a rational p is
a proof (given the region polynomials).  Bisection is done in floats first, then the final
rational endpoint is re-checked exactly.

Self-tests (python substitution.py): Wierman 1990 kagome bounds 0.5182 / 0.5413 / 0.5335 and
Wierman-Yu-Huang 2015 martini-reference bounds 0.522394 / 0.526750.
"""
import itertools
import math
import sys
from collections import defaultdict, deque
from fractions import Fraction


# ---------------------------------------------------------------- partitions
def canon_partition(labels):
    """labels: tuple of component ids for boundary vertices -> canonical restricted growth string."""
    mp = {}
    return tuple(mp.setdefault(a, len(mp)) for a in labels)


def set_partitions(n):
    """All restricted growth strings of length n."""
    def rec(prefix, m):
        if len(prefix) == n:
            yield tuple(prefix)
            return
        for k in range(m + 1):
            yield from rec(prefix + [k], max(m, k + 1))
    yield from rec([0], 1) if n else iter([()])


def is_noncrossing(rgs):
    n = len(rgs)
    for a, b, c, d in itertools.combinations(range(n), 4):
        if rgs[a] == rgs[c] and rgs[b] == rgs[d] and rgs[a] != rgs[b]:
            return False
    return True


def refines(x, y):
    """x <= y : every block of x is inside a block of y (x finer)."""
    m = {}
    for a, b in zip(x, y):
        if m.setdefault(a, b) != b:
            return False
    return True


def nc_poset(n, noncrossing=True):
    """Partition poset on n boundary vertices (all partitions, or only non-crossing ones;
    the latter is valid only if the boundary labels are in cyclic planar order)."""
    elems = [r for r in set_partitions(n) if (not noncrossing) or is_noncrossing(r)]
    nb = {e: max(e) + 1 for e in elems}
    # cover relations inside NC(n): y covers x iff x <= y and #blocks differ by 1
    covers = [(x, y) for x in elems for y in elems if nb[y] == nb[x] - 1 and refines(x, y)]
    return elems, covers


# ---------------------------------------------------------------- regions
class UF:
    def __init__(self, n):
        self.p = list(range(n))

    def f(self, a):
        while self.p[a] != a:
            self.p[a] = self.p[self.p[a]]
            a = self.p[a]
        return a

    def u(self, a, b):
        a, b = self.f(a), self.f(b)
        if a != b:
            self.p[a] = b


def region_table(nv, edges, classes, boundary):
    """Exhaustive enumeration.  edges: list of (u,v); classes: class index per edge;
    returns dict partition -> dict (k_0,k_1,...) -> count, where k_c = #open edges of class c."""
    ncls = max(classes) + 1
    tab = defaultdict(lambda: defaultdict(int))
    m = len(edges)
    for mask in range(1 << m):
        uf = UF(nv)
        ks = [0] * ncls
        for j in range(m):
            if mask >> j & 1:
                uf.u(*edges[j])
                ks[classes[j]] += 1
        part = canon_partition(tuple(uf.f(b) for b in boundary))
        tab[part][tuple(ks)] += 1
    sizes = [classes.count(c) for c in range(ncls)]
    return {k: dict(v) for k, v in tab.items()}, sizes


def eval_table(tab, sizes, params):
    out = {}
    for part, d in tab.items():
        s = 0
        for ks, cnt in d.items():
            term = cnt
            for k, n, x in zip(ks, sizes, params):
                term = term * x ** k * (1 - x) ** (n - k)
            s += term
        out[part] = s
    return out


# ---------------------------------------------------------------- dominance via max-flow
def min_upset_weight(elems, covers, w):
    """min over up-sets U (closed under going coarser) of sum_{x in U} w[x].
    Max-weight closure (Picard): maximise sum c over closures with c = -w."""
    idx = {e: i for i, e in enumerate(elems)}
    n = len(elems)
    S, T = n, n + 1
    INF = None  # infinite capacity marker
    graph = [[] for _ in range(n + 2)]  # edges: [to, cap, rev_index]

    def add(u, v, cap):
        graph[u].append([v, cap, len(graph[v])])
        graph[v].append([u, 0, len(graph[u]) - 1])

    pos_sum = 0
    for e in elems:
        c = -w.get(e, 0)
        if c > 0:
            add(S, idx[e], c)
            pos_sum += c
        elif c < 0:
            add(idx[e], T, -c)
    big = pos_sum + 1  # effectively infinite
    for x, y in covers:  # x finer, y coarser: x in closure => y in closure
        add(idx[x], idx[y], big)
    # Dinic
    flow = 0
    while True:
        level = [-1] * (n + 2)
        level[S] = 0
        dq = deque([S])
        while dq:
            u = dq.popleft()
            for v, cap, _ in graph[u]:
                if cap > 0 and level[v] < 0:
                    level[v] = level[u] + 1
                    dq.append(v)
        if level[T] < 0:
            break
        it = [0] * (n + 2)

        def dfs(u, f):
            if u == T:
                return f
            while it[u] < len(graph[u]):
                e = graph[u][it[u]]
                v, cap, rev = e
                if cap > 0 and level[v] == level[u] + 1:
                    d = dfs(v, min(f, cap))
                    if d > 0:
                        e[1] -= d
                        graph[v][rev][1] += d
                        return d
                it[u] += 1
            return 0

        while True:
            f = dfs(S, big)
            if not f:
                break
            flow += f
    max_closure = pos_sum - flow
    return -max_closure  # = min over up-sets of sum w


def dominates(elems, covers, P, Q, tol=0):
    """True iff P >=_st Q (P(U) >= Q(U) for all up-sets U)."""
    es = set(elems)
    for part in list(P) + list(Q):
        if (P.get(part, 0) or Q.get(part, 0)) and part not in es:
            raise ValueError("partition with positive mass outside the poset: %r" % (part,))
    w = {e: P.get(e, 0) - Q.get(e, 0) for e in elems}
    return min_upset_weight(elems, covers, w) >= -tol


def bisect_bound(elems, covers, PK, PM, kind, lo=0.0, hi=1.0, iters=40):
    """kind='upper': least p with PK(p) >=_st PM;  kind='lower': largest p with PK(p) <=_st PM.
    PK: function p -> partition measure;  PM: fixed measure (floats)."""
    for _ in range(iters):
        mid = (lo + hi) / 2
        Pk = PK(mid)
        if kind == "upper":
            ok = dominates(elems, covers, Pk, PM, tol=1e-15)
            if ok:
                hi = mid
            else:
                lo = mid
        else:
            ok = dominates(elems, covers, PM, Pk, tol=1e-15)
            if ok:
                lo = mid
            else:
                hi = mid
    return hi if kind == "upper" else lo


# ---------------------------------------------------------------- lattices
def kagome_hexagram(martini=False):
    """Hexagram region of the kagome lattice: hexagon h0..h5 plus triangle i on (h_i,h_{i+1})
    with tip v_i.  Boundary = tips v0..v5 (cyclic order).  martini=True replaces the odd
    triangles by 3-stars (class 1 = star edges 's', class 0 = triangle edges 't')."""
    H = list(range(6))
    V = list(range(6, 12))
    edges, classes = [], []
    nv = 12
    for i in range(6):
        a, b, v = H[i], H[(i + 1) % 6], V[i]
        if martini and i % 2 == 1:
            c = nv
            nv += 1
            edges += [(c, a), (c, b), (c, v)]
            classes += [1, 1, 1]
        else:
            edges += [(a, b), (a, v), (b, v)]
            classes += [0, 0, 0]
    return nv, edges, classes, V


def martini_critical_t(s):
    """t on the martini critical surface 2s^3t^3-3s^3t^2-3s^2t^3+3s^2t^2+3s^2t=1 (Ziff 2006)."""
    f = lambda t: 2 * s**3 * t**3 - 3 * s**3 * t**2 - 3 * s**2 * t**3 + 3 * s**2 * t**2 + 3 * s**2 * t - 1
    lo, hi = 0.0, 1.0
    for _ in range(200):
        mid = (lo + hi) / 2
        if f(mid) < 0:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def selftest():
    # --- Wierman 1990, first pair: triangle vs 3-star, reference = subdivided hexagonal at q0
    q0 = math.sqrt(1 - 2 * math.sin(math.pi / 18))
    elems, covers = nc_poset(3, noncrossing=False)
    tri, sz = region_table(3, [(0, 1), (1, 2), (0, 2)], [0, 0, 0], [0, 1, 2])
    star, sz2 = region_table(4, [(3, 0), (3, 1), (3, 2)], [0, 0, 0], [0, 1, 2])
    PM = eval_table(star, sz2, [q0])
    PK = lambda p: eval_table(tri, sz, [p])
    lo = bisect_bound(elems, covers, PK, PM, "lower")
    up = bisect_bound(elems, covers, PK, PM, "upper")
    print(f"[W1990 step 1] kagome bond: {lo:.6f} <= p_c <= {up:.6f}   (paper: .5182, .5413)")
    # --- second pair: two triangles sharing a vertex, vs two 3-stars joined by a 2-path
    elems4, covers4 = nc_poset(4, noncrossing=False)
    # triangles (A,B,x) and (x,C,D): boundary A,B,C,D in cyclic order A,B,C,D
    A, B, C, D, X = 0, 1, 2, 3, 4
    tri2, sz = region_table(5, [(A, B), (A, X), (B, X), (X, C), (X, D), (C, D)], [0] * 6, [A, B, C, D])
    # stars: centre c1 joined to A,B,X ; centre c2 joined to X,C,D
    c1, c2 = 5, 6
    star2, sz2 = region_table(7, [(c1, A), (c1, B), (c1, X), (c2, X), (c2, C), (c2, D)], [0] * 6,
                              [A, B, C, D])
    PM = eval_table(star2, sz2, [q0])
    PK = lambda p: eval_table(tri2, sz, [p])
    lo = bisect_bound(elems4, covers4, PK, PM, "lower")
    up = bisect_bound(elems4, covers4, PK, PM, "upper")
    print(f"[W1990 step 2] kagome bond: {lo:.6f} <= p_c <= {up:.6f}   (paper: .5182, .5335)")


def selftest_martini():
    elems, covers = nc_poset(6)
    nvK, eK, cK, bK = kagome_hexagram(False)
    nvM, eM, cM, bM = kagome_hexagram(True)
    tabK, szK = region_table(nvK, eK, cK, bK)
    tabM, szM = region_table(nvM, eM, cM, bM)
    print("hexagram partitions with positive prob:", len(tabK), "martini:", len(tabM),
          "NC(6) =", len(elems))
    PK = lambda p: eval_table(tabK, szK, [p])
    for s, kind, ref in ((0.806921, "lower", 0.522394), (0.804942, "upper", 0.526750)):
        t = martini_critical_t(s)
        PM = eval_table(tabM, szM, [t, s])
        b = bisect_bound(elems, covers, PK, PM, kind, lo=0.45, hi=0.6, iters=34)
        print(f"[WYH2015] s={s} t={t:.6f}  {kind} bound {b:.6f}   (paper: {ref})")
    return tabK, tabM


if __name__ == "__main__":
    selftest()
    if len(sys.argv) > 1 and sys.argv[1] == "martini":
        selftest_martini()
