"""Independent referee check (no imports from the lab code) of the (4,6,12) AB lower bound.
Brute force over all edge states (numpy), exact integer laws, exact max-flow dominance on the
full partition lattice Pi(n) (not NC(n)), crit of the G6 generator by brute force."""
import sys, time, itertools
from fractions import Fraction
import numpy as np
import networkx as nx

sys.stdout.reconfigure(encoding="utf-8")
T0 = time.time()


def law(nv, edges, classes, ncls, terms):
    """Exhaustive: returns dict partition(tuple RGS over terms) -> Counter{count-vector: #configs}."""
    m = len(edges)
    N = 1 << m
    cfg = np.arange(N, dtype=np.int64)
    lab = np.tile(np.arange(nv, dtype=np.int8), (N, 1))
    openm = [((cfg >> k) & 1).astype(bool) for k in range(m)]
    changed = True
    while changed:
        changed = False
        for k, (u, v) in enumerate(edges):
            o = openm[k]
            lu, lv = lab[:, u], lab[:, v]
            mn = np.minimum(lu, lv)
            upd = o & (lu != lv)
            if upd.any():
                changed = True
                # relabel whole classes: label lu or lv -> mn  (repeat until stable)
                lab[upd, u] = mn[upd]
                lab[upd, v] = mn[upd]
        # pointer-jumping style closure: label of a vertex := label of vertex named by its label
    # canonical RGS code of the terminals
    t = len(terms)
    TL = lab[:, terms].astype(np.int64)
    code = np.zeros(N, dtype=np.int64)
    for i in range(t):
        first = np.full(N, i, dtype=np.int64)
        for j in range(i - 1, -1, -1):
            first = np.where(TL[:, j] == TL[:, i], j, first)
        code = code * t + first
    cnt = np.zeros((N, ncls), dtype=np.int64)
    for k, c in enumerate(classes):
        cnt[:, c] += openm[k]
    key = code
    for c in range(ncls):
        key = key * (m + 1) + cnt[:, c]
    u, mult = np.unique(key, return_counts=True)
    out = {}
    for kk, mu in zip(u.tolist(), mult.tolist()):
        cv = []
        for c in range(ncls):
            cv.append(kk % (m + 1)); kk //= (m + 1)
        cv.reverse()
        digs = []
        for i in range(t):
            digs.append(kk % t); kk //= t
        digs.reverse()
        out.setdefault(tuple(digs), {})[tuple(cv)] = mu
    nper = [classes.count(c) for c in range(ncls)]
    return out, nper


def evaluate(L, nper, params):
    """exact: returns {partition: numerator}, common denominator."""
    params = [Fraction(x) for x in params]
    D = 1
    for x, n in zip(params, nper):
        D *= x.denominator ** n
    pw = []
    for x, n in zip(params, nper):
        a, d = x.numerator, x.denominator
        pw.append([a ** k * (d - a) ** (n - k) for k in range(n + 1)])
    res = {}
    for part, dct in L.items():
        s = 0
        for cv, mu in dct.items():
            w = mu
            for c, k in enumerate(cv):
                w *= pw[c][k]
            s += w
        res[part] = s
    assert sum(res.values()) == D
    return res, D


def set_partitions(n):
    def rec(i, cur, mx):
        if i == n:
            yield tuple(cur); return
        for b in range(mx + 2):
            cur.append(b); yield from rec(i + 1, cur, max(mx, b)); cur.pop()
    yield from rec(0, [], -1)


def rgs_canon(blocks_of):  # tuple of block ids -> RGS "first index" code used by law()
    first = {}
    out = []
    for i, b in enumerate(blocks_of):
        if b not in first:
            first[b] = i
        out.append(first[b])
    return tuple(out)


def dominance_gap(Pnum, PD, Qnum, QD, n):
    """min over up-sets U of Pi(n) of (Q(U) - P(U)) * PD*QD (exact int via max-flow)."""
    parts = [rgs_canon(p) for p in set_partitions(n)]
    idx = {p: i for i, p in enumerate(parts)}
    for k in list(Pnum) + list(Qnum):
        assert k in idx, k
    w = {}
    for p in parts:
        w[p] = Qnum.get(p, 0) * PD - Pnum.get(p, 0) * QD
    assert sum(w.values()) == 0
    G = nx.DiGraph()
    G.add_node("s"); G.add_node("t")
    negsum = 0
    for p in parts:
        c = -w[p]          # closure weight
        if c > 0:
            G.add_edge("s", p, capacity=c)
        elif c < 0:
            G.add_edge(p, "t", capacity=-c)
            negsum += 0
    # cover arcs: merge two blocks (finer -> coarser), infinite capacity
    narcs = 0
    for p in parts:
        blocks = sorted(set(p))
        for a, b in itertools.combinations(blocks, 2):
            q = rgs_canon(tuple(a if x == b else x for x in p))
            G.add_edge(p, q)
            narcs += 1
    posC = sum(-w[p] for p in parts if -w[p] > 0)
    fv, _ = nx.maximum_flow(G, "s", "t")
    # max closure value of c = posC - mincut ; min_U sum_U w = -(posC - fv)
    return fv - posC, len(parts), narcs


# ---------------------------------------------------------------- (4,6,12) region AB
# vertices: a0..a5 = 0..5 ; c0..c5 = 6..11 ; g0..g3 = 12..15 ; z (B-centre, ref only) = 16
a = list(range(6)); c = list(range(6, 12)); g = list(range(12, 16)); z = 16
hexA = [(a[i], a[(i + 1) % 6]) for i in range(6)]
bridges = [(a[0], c[1]), (a[1], c[0]), (a[2], g[0]), (a[3], g[1]), (a[4], g[2]), (a[5], g[3])]
hexB = [(c[i], c[(i + 1) % 6]) for i in range(6)]
arms = [(z, c[i]) for i in range(6)]
sides = [(c[0], c[1]), (c[2], c[3]), (c[4], c[5])]
boundary = [c[2], c[3], c[4], c[5], g[0], g[1], g[2], g[3]]

GE = hexA + bridges + hexB
GC = [0] * 18
RE = hexA + bridges + arms + sides
RC = [0] * 6 + [1] * 6 + [2] * 6 + [3] * 3

# generator G6 (terminals z0,z1,z2): a0..a5, u0..u5 (bridge ends), z0..z2
ga = list(range(6)); gu = list(range(6, 12)); gz = [12, 13, 14]
GEN = [(ga[i], ga[(i + 1) % 6]) for i in range(6)] + [(ga[i], gu[i]) for i in range(6)] + \
      [(gu[i], gz[i // 2]) for i in range(6)] + [(gu[0], gu[1]), (gu[2], gu[3]), (gu[4], gu[5])]
GENC = [0] * 6 + [1] * 6 + [2] * 6 + [3] * 3

LG, nG = law(16, GE, GC, 1, boundary)
print("G law: %d partitions  (%.1fs)" % (len(LG), time.time() - T0))
LR, nR = law(17, RE, RC, 4, boundary)
print("R law: %d partitions  (%.1fs)" % (len(LR), time.time() - T0))
LGEN, nGEN = law(15, GEN, GENC, 4, gz)
print("generator: %d partitions  (%.1fs)" % (len(LGEN), time.time() - T0))


def crit(params):
    num, D = evaluate(LGEN, nGEN, params)
    return Fraction(num.get((0, 0, 0), 0) - num.get((0, 1, 2), 0), D)


# sanity: b = r = 1 -> triangular: crit = -(h^3 - 3h + 1) for any y ; h = 1, y = 0 -> honeycomb
for hh, yy in [(Fraction(1, 3), Fraction(1, 5)), (Fraction(3, 7), Fraction(2, 3))]:
    assert crit((hh, 1, 1, yy)) == -(hh ** 3 - 3 * hh + 1), "triangular specialisation"
for bb, rr in [(Fraction(1, 3), Fraction(4, 5)), (Fraction(5, 7), Fraction(2, 3))]:
    q = 1 - (1 - bb * rr) ** 2
    assert crit((1, bb, rr, 0)) == -(q ** 3 - 3 * q ** 2 + 1), "honeycomb specialisation"
print("generator specialisations OK")

p = Fraction(6725921, 10 ** 7)
theta = (Fraction(671191407, 10 ** 9), Fraction(674121093, 10 ** 9),
         Fraction(678327193103, 10 ** 12), Fraction(205224609, 25 * 10 ** 7))
cr = crit(theta)
print("crit(theta) = %.4e  (sign %s)" % (float(cr), "NEG -> exp. decay" if cr < 0 else "NONNEG"))
Pn, PD = evaluate(LG, nG, (p,))
Qn, QD = evaluate(LR, nR, theta)
gap, nn, na = dominance_gap(Pn, PD, Qn, QD, 8)
print("Pi(8): %d nodes, %d cover arcs" % (nn, na))
print("lower AB: min_U [Q(U)-P(U)] = %.4e  -> %s  (%.1fs)" %
      (gap / (PD * QD), "DOMINANCE HOLDS (exact)" if gap >= 0 else "FAILS", time.time() - T0))
for pt in [Fraction(6725930, 10 ** 7), Fraction(6726, 10 ** 4)]:
    Pn2, PD2 = evaluate(LG, nG, (pt,))
    gap2, _, _ = dominance_gap(Pn2, PD2, Qn, QD, 8)
    print("  same theta, p = %s : min = %.4e -> %s" % (float(pt), gap2 / (PD2 * QD),
                                                      "holds" if gap2 >= 0 else "fails"))
print("total %.1fs" % (time.time() - T0))
