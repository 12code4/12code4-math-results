#!/usr/bin/env python3
"""Referee checker (machine 3) for the claimed bound p_c^bond(4,6,12) <= p* (region F, free A-core law,
free piece law), certificate results/m3_4612/cert_F_core_7079776.json.

Independent of the lab code: own geometry (geom.py), own brute-force unit laws, own generator crit
(exact Fractions), own generic cell DP modulo primes (celldp.c) + CRT in Python ints, own NC(12)
and covers, own W, own Dinic (dinic.c), own Python-int flow re-check, exact evaluation of the
violating up-set of the control.  Only the certificate's numbers (p*, x, piece law) are taken from
the json.

usage:  python3 ref4612up.py CERT.json [--p a/b] [--tests] [--edge-dp]
"""
from __future__ import annotations

import argparse
import itertools
import json
import math
import os
import resource
import struct
import subprocess
import sys
import time
from fractions import Fraction as Fr

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import geom  # noqa: E402

K = 58
BIN = os.environ.get("REF_BIN", os.path.join(HERE, "bin"))
TMP = os.environ.get("REF_TMP", "/tmp")
T0 = time.time()


def log(*a):
    print("[%7.1fs]" % (time.time() - T0), *a, flush=True)


# ------------------------------------------------------------------ primes / CRT
def is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):   # deterministic below 3.3e24
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def primes_below(top, k):
    out, n = [], top - 1
    while len(out) < k:
        if is_prime(n):
            out.append(n)
        n -= 2 if n % 2 else 1
    return out


def crt(res, ps):
    x, m = 0, 1
    for r, p in zip(res, ps):
        t = (r - x) * pow(m, -1, p) % p
        x += m * t
        m *= p
    return x, m


# ------------------------------------------------------------------ partitions
def rgs(labels):
    mp, out = {}, []
    for l in labels:
        if l not in mp:
            mp[l] = len(mp)
        out.append(mp[l])
    return tuple(out)


def crossing(r, order=None):
    n = len(r)
    order = list(range(n)) if order is None else order
    c = [r[i] for i in order]
    for a, b, cc, d in itertools.combinations(range(n), 4):
        if c[a] == c[cc] and c[b] == c[d] and c[a] != c[b]:
            return True
    return False


def nc_partitions(n):
    """All non-crossing partitions of 0..n-1 (index order) as RGS tuples, by the stack method."""
    out = []

    def rec(i, lab, stack, nb):
        if i == n:
            out.append(tuple(lab))
            return
        # new block
        lab.append(nb)
        rec(i + 1, lab, stack + [nb], nb + 1)
        lab.pop()
        # join an open block; blocks above it on the stack close
        for d in range(len(stack)):
            b = stack[d]
            lab.append(b)
            rec(i + 1, lab, stack[:d + 1], nb)
            lab.pop()
    rec(0, [], [], 0)
    return out


def components(nv, links):
    par = list(range(nv))

    def fd(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for a, b in links:
        ra, rb = fd(a), fd(b)
        if ra != rb:
            par[ra] = rb
    return [fd(v) for v in range(nv)]


# ------------------------------------------------------------------ certificate input
def load_cert(path):
    d = json.load(open(path))
    xd = int(d["x_den"])
    xn = [int(v) for v in d["x_num"]]
    assert len(xn) == 132 and all(v >= 0 for v in xn) and sum(xn) == xd, "core law not a probability"
    parts = [tuple(p) for p in d["parts"]]
    assert len(set(parts)) == 132 and all(rgs(p) == p for p in parts)
    pc = [Fr(s) for s in d["piece"]]
    pc.append(1 - sum(pc))
    assert all(v >= 0 for v in pc) and sum(pc) == 1, "piece law not a probability"
    return d, xn, xd, parts, pc


def my_tips(a):
    """Tips of A-site a in a fixed order (by nbr direction, then corner angle); with angles."""
    xa, ya = geom.site_xy(*a)
    out = []
    for ang, b, pr in geom.tips(a):
        for v in pr:
            out.append((v, math.degrees(math.atan2(v[1] / 1e6 - ya, v[0] / 1e6 - xa)) % 360))
    return out


def core_law(a, d, xn, parts):
    """Transport the json core law to A-site a by matching tips by direction from the A-centre."""
    mine = my_tips(a)
    perm = []
    for (u, w) in d["tips_xy"]:
        ang = math.degrees(math.atan2(w, u)) % 360
        dist = [min(abs(ang - t), 360 - abs(ang - t)) for _, t in mine]
        k = min(range(6), key=lambda i: dist[i])
        assert dist[k] < 8 and sorted(dist)[1] > 15, "ambiguous tip match"
        perm.append(k)
    assert sorted(perm) == list(range(6))
    verts = [v for v, _ in mine]
    order = sorted(range(6), key=lambda i: mine[i][1])          # counter-clockwise about a
    law = {}
    for p, num in zip(parts, xn):
        lab = [None] * 6
        for i, k in enumerate(perm):
            lab[k] = p[i]
        r = rgs(lab)
        assert r not in law
        law[r] = num
    nc6 = set()
    for r in nc_partitions(6):          # NC in ccw order, expressed in my tip order
        lab = [None] * 6
        for pos, i in enumerate(order):
            lab[i] = r[pos]
        nc6.add(rgs(lab))
    assert set(law) == nc6, "core law support != the 132 NC partitions of the tips (ccw order)"
    return verts, law


PIECE_RGS = [(0, 0, 0), (0, 0, 1), (0, 1, 0), (0, 1, 1), (0, 1, 2)]  # alpha, beta, g1, g2, eps


# ------------------------------------------------------------------ crit by brute force
def crit_exact(d, xn, xd, parts, pc):
    a = ("A", 0, 0)
    verts, law = core_law(a, d, xn, parts)
    nb = geom.nbrs(a)
    assert [ang for ang, _ in nb] == [90, 210, 330]
    pieces = [geom.piece_vertices(a, b) for _, b in nb]
    terms = [pv[2] for pv in pieces]
    allv = verts + terms
    vid = {v: i for i, v in enumerate(allv)}
    mu = {}
    for r, num in law.items():
        for combo in itertools.product(range(5), repeat=3):
            links = [(vid[verts[i]], vid[verts[j]]) for i in range(6) for j in range(i) if r[i] == r[j]]
            w = Fr(num, xd)
            for pv, o in zip(pieces, combo):
                rr = PIECE_RGS[o]
                w *= pc[o]
                ids = [vid[v] for v in pv]
                links += [(ids[i], ids[j]) for i in range(3) for j in range(i) if rr[i] == rr[j]]
            comp = components(len(allv), links)
            t = rgs([comp[vid[c]] for c in terms])
            mu[t] = mu.get(t, 0) + w
    assert sum(mu.values()) == 1
    name = {(0, 0, 0): "ABC", (0, 0, 1): "AB|C", (0, 1, 0): "AC|B", (0, 1, 1): "BC|A", (0, 1, 2): "none"}
    mu = {name[t]: v for t, v in mu.items()}
    return mu["ABC"] - mu["none"], mu


# ------------------------------------------------------------------ cells
def unit_law_bf(edges, terms, pa, pb):
    """Brute force: law (integer numerators over (pa+pb)^|E|) of the partition of terms."""
    vs = sorted({v for e in edges for v in e})
    vid = {v: i for i, v in enumerate(vs)}
    law = {}
    ne = len(edges)
    for mask in range(1 << ne):
        links = [(vid[edges[i][0]], vid[edges[i][1]]) for i in range(ne) if mask >> i & 1]
        comp = components(len(vs), links)
        r = rgs([comp[vid[t]] for t in terms])
        k = bin(mask).count("1")
        law[r] = law.get(r, 0) + pa ** k * pb ** (ne - k)
    assert sum(law.values()) == (pa + pb) ** ne
    return law


def write_dp(path, vlist, boundary, cells, primes):
    vid = {v: i for i, v in enumerate(vlist)}
    with open(path, "w") as f:
        f.write("%d %d %s\n" % (len(vlist), len(boundary), " ".join(str(vid[b]) for b in boundary)))
        f.write("%d\n" % len(cells))
        for vs, law in cells:
            f.write("%d %s %d\n" % (len(vs), " ".join(str(vid[v]) for v in vs), len(law)))
            for r, w in law:
                assert w >= 0
                f.write("%s %d\n" % (" ".join(map(str, r)), w))
        f.write("%d %s\n" % (len(primes), " ".join(map(str, primes))))


def run_dp(inp, primes, D, tag):
    t = time.time()
    exe = os.path.join(BIN, "celldp")
    with open(inp) as fi:
        pr = subprocess.run([exe], stdin=fi, capture_output=True, text=True)
    if pr.returncode != 0:
        raise SystemExit("celldp failed: " + pr.stderr[-2000:])
    stats = [l for l in pr.stderr.splitlines()]
    out = {}
    M = 1
    for p in primes:
        M *= p
    assert M > D, "CRT modulus too small"
    tot = 0
    for line in pr.stdout.splitlines():
        a, b = line.split(":")
        r = tuple(int(v) for v in a.split())
        N, _ = crt([int(v) for v in b.split()], primes)
        assert 0 <= N <= D, "numerator out of [0, D]"
        assert r not in out
        out[r] = N
        tot += N
    assert tot == D, "numerators do not sum to D"
    log("  %s: %d final states (structural), %d with positive mass; peak %s; %.1fs"
        % (tag, len(out), sum(1 for v in out.values() if v > 0), stats[-1], time.time() - t))
    return out, stats


# ------------------------------------------------------------------ main
def build(F, bd, d, xn, xd, parts, pc, p):
    pa, pb = p.numerator, p.denominator - p.numerator
    ring = F.sites                          # cyclic order B,A,B,A,B,A
    # lattice cells: brute-force unit laws
    lat_cells, lat_edge_cells = [], []
    unit_terms = {}
    for s in ring:
        if s[0] == "A":
            E = geom.a_unit(s)
            terms = [v for _, _, pr in geom.tips(s) for v in pr]
        else:
            E = geom.b_unit(s)
            terms = [geom.corner(s, k) for k in range(6)]
        law = unit_law_bf(E, terms, pa, pb)
        lat_cells.append((terms, sorted(law.items())))
        unit_terms[s] = (E, terms)
        # bond cells, ordered corner by corner (bridges at corner k, then hexagon edge k -> k+1)
        hx = [geom.corner(s, k) for k in range(6)]
        rest = [e for e in E if not (e[0] in hx and e[1] in hx)]
        for k in range(6):
            for e in rest:
                if hx[k] in e:
                    lat_edge_cells.append((list(e), [((0, 0), pa), ((0, 1), pb)]))
            lat_edge_cells.append(([hx[k], hx[(k + 1) % 6]], [((0, 0), pa), ((0, 1), pb)]))
    assert len(lat_edge_cells) == 54
    # reference cells, same ring order: core(A), then the three pieces of each B
    ref_cells = []
    pnum = [v * 10 ** 12 for v in pc]
    assert all(v.denominator == 1 for v in pnum)
    pnum = [int(v) for v in pnum]
    for s in ring:
        if s[0] == "A":
            verts, law = core_law(s, d, xn, parts)
            assert xd == 10 ** 12
            ref_cells.append((verts, sorted(law.items())))
        else:
            for _, a in geom.nbrs(s):
                ref_cells.append((list(geom.piece_vertices(a, s)), list(zip(PIECE_RGS, pnum))))
    assert len(ref_cells) == 3 + 9
    return lat_cells, lat_edge_cells, ref_cells, (pa + pb) ** 54, 10 ** (12 * 12)


def vlist_of(cells):
    s = []
    seen = set()
    for vs, _ in cells:
        for v in vs:
            if v not in seen:
                seen.add(v)
                s.append(v)
    return s


def selftests(primes):
    """DP engine vs brute force on small systems."""
    log("self-tests: celldp vs brute force")
    # (1) a small graph: A(0,0)-unit + B(0,0)-hexagon, bond cells, boundary = 10 vertices
    a, b = ("A", 0, 0), ("B", 0, 0)
    E = geom.a_unit(a) + geom.b_unit(b)
    terms = [v for _, _, pr in geom.tips(a) for v in pr] + [geom.corner(b, k) for k in range(6)]
    terms = list(dict.fromkeys(terms))
    pa, pb = 3, 4
    bf = unit_law_bf(E, terms, pa, pb)
    cells = [(list(e), [((0, 0), pa), ((0, 1), pb)]) for e in E]
    vl = vlist_of(cells)
    path = os.path.join(TMP, "ref4612_t1.txt")
    write_dp(path, vl, terms, cells, primes)
    got, _ = run_dp(path, primes, (pa + pb) ** len(E), "test1 (A+B unit, %d edges, %d terms)" % (len(E), len(terms)))
    assert {r: v for r, v in got.items() if v} == bf, "test1 mismatch"
    log("  test1 OK: %d partitions identical to brute force over 2^%d" % (len(bf), len(E)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cert")
    ap.add_argument("--p", default=None, help="override p (control)")
    ap.add_argument("--tests", action="store_true")
    ap.add_argument("--edge-dp", action="store_true", help="also compute P with bond cells and compare")
    ap.add_argument("--nprimes", type=int, default=18)
    ap.add_argument("--edge-primes", type=int, default=3)
    ap.add_argument("--save", default=None, help="save W and partitions (json) here")
    args = ap.parse_args()

    primes = primes_below(1 << 61, args.nprimes)
    if args.tests:
        selftests(primes)

    d, xn, xd, parts, pc = load_cert(args.cert)
    p = Fr(args.p) if args.p else Fr(d["p"])
    log("certificate %s: p = %s = %.10f; core law: 132 entries >= 0 summing to %d; piece law %s"
        % (args.cert, p, float(p), xd, [str(v) for v in pc]))

    F, bd, _ = geom.check_tiling()
    ng = geom.check_generators()
    log("geometry: F = %s; 54 edges; translates tile units/edges disjointly; lattice boundary == "
        "reference boundary (12); B-corner core/piece ownership OK (%d corners, %d centres in 3 generators)"
        % (F.sites, ng[0], ng[1]))

    crit, mu = crit_exact(d, xn, xd, parts, pc)
    log("crit = mu_ABC - mu_none = %s ~ %.6e  (json %s: %s)" % (crit, float(crit), d["crit"],
        "EQUAL" if Fr(d["crit"]) == crit else "DIFFERENT"))
    log("mu = " + ", ".join("%s %.6f" % (k, float(v)) for k, v in mu.items()) +
        "; all > 0: %s; json mu equal: %s" % (all(v > 0 for v in mu.values()),
                                             all(Fr(d["mu"][k]) == v for k, v in mu.items())))
    assert crit > 0 and all(v > 0 for v in mu.values())

    lat_cells, lat_edge_cells, ref_cells, DP_, DQ = build(F, bd, d, xn, xd, parts, pc, p)
    log("unit laws by brute force: A-units %s partitions, B-units %s partitions"
        % ([len(c[1]) for c, s in zip(lat_cells, F.sites) if s[0] == "A"],
           [len(c[1]) for c, s in zip(lat_cells, F.sites) if s[0] == "B"]))
    vl = vlist_of(lat_cells)
    pathP = os.path.join(TMP, "ref4612_P.txt")
    write_dp(pathP, vl, bd, lat_cells, primes)
    P, _ = run_dp(pathP, primes, DP_, "P (lattice, unit cells)")
    if args.edge_dp:
        vle = vlist_of(lat_edge_cells)
        pe = os.path.join(TMP, "ref4612_Pe.txt")
        ep = primes[:args.edge_primes]
        write_dp(pe, vle, bd, lat_edge_cells, ep)
        t = time.time()
        with open(pe) as fi:
            pr = subprocess.run([os.path.join(BIN, "celldp")], stdin=fi, capture_output=True, text=True)
        assert pr.returncode == 0, pr.stderr[-500:]
        n = 0
        for line in pr.stdout.splitlines():
            a, b = line.split(":")
            r = tuple(int(v) for v in a.split())
            res = [int(v) for v in b.split()]
            assert res == [P.get(r, 0) % q for q in ep], "bond-cell DP != unit-cell DP"
            n += 1
        assert n == len(P)
        log("  P with 54 bond cells (order corner by corner): %d states, residues mod %d primes identical "
            "to the unit-cell P; %s; %.1fs" % (n, len(ep), pr.stderr.splitlines()[-1], time.time() - t))
    vq = vlist_of(ref_cells)
    pathQ = os.path.join(TMP, "ref4612_Q.txt")
    write_dp(pathQ, vq, bd, ref_cells, primes)
    Q, _ = run_dp(pathQ, primes, DQ, "Q (reference: 3 cores + 9 pieces)")

    struct_supp = set(P) | set(Q)
    supp = {r for r in P if P[r]} | {r for r in Q if Q[r]}
    log("support: structural |P u Q| = %d, positive mass %d (P %d, Q %d)"
        % (len(struct_supp), len(supp), sum(1 for v in P.values() if v), sum(1 for v in Q.values() if v)))

    t = time.time()
    nc = nc_partitions(12)
    assert len(nc) == 208012
    idx = {r: i for i, r in enumerate(nc)}
    for r in struct_supp:
        assert r in idx, ("realised partition is crossing", r)
    from array import array
    au, av = array("i"), array("i")
    for i, r in enumerate(nc):
        nb = max(r) + 1
        for b1 in range(nb):
            for b2 in range(b1 + 1, nb):
                y = rgs([b1 if l == b2 else l for l in r])
                j = idx.get(y)
                if j is not None:
                    au.append(i)
                    av.append(j)
    M = len(au)
    from math import comb
    log("NC(12): %d partitions (= Catalan 12), %d covers (C(24,10) = %d); every realised partition "
        "(structural, %d) is non-crossing in the cyclic boundary order; %.1fs"
        % (len(nc), M, comb(24, 10), len(struct_supp), time.time() - t))
    bot = idx[tuple(range(12))]

    # W = floor(2^K (P - Q)) exactly
    den = DP_ * DQ
    W = [0] * len(nc)
    for r in supp:
        num = (P.get(r, 0) * DQ - Q.get(r, 0) * DP_) << K
        W[idx[r]] = num // den                     # floor, so W <= 2^K w
    for r in supp:
        i = idx[r]
        assert W[i] * den <= (P.get(r, 0) * DQ - Q.get(r, 0) * DP_) << K
        assert abs(W[i]) < 1 << 62
    tv = sum(abs(P.get(r, 0) * DQ - Q.get(r, 0) * DP_) for r in supp)
    log("W = floor(2^58 (P - Q)) exactly (W <= 2^58 w asserted for all %d); sum|w|/2 = %.6f; "
        "W_bottom = %d (bottom excluded)" % (len(supp), float(Fr(tv, 2 * den)), W[bot]))

    fin = os.path.join(TMP, "ref4612_flow.in")
    fout = os.path.join(TMP, "ref4612_flow.out")
    with open(fin, "wb") as f:
        f.write(struct.pack("<qqq", len(nc), M, bot))
        array("q", W).tofile(f)
        inter = array("i", bytes(8 * M))
        inter[0::2] = au
        inter[1::2] = av
        inter.tofile(f)
    del inter
    t = time.time()
    pr = subprocess.run([os.path.join(BIN, "dinic"), fin, fout], capture_output=True, text=True)
    assert pr.returncode == 0, pr.stderr
    with open(fout, "rb") as f:
        mf, dem = struct.unpack("<qq", f.read(16))
        fl = array("q")
        fl.fromfile(f, M)
        reach = f.read(len(nc))
    log("max-flow (own Dinic): %d of demand %d; %s; %.1fs" % (mf, dem, pr.stderr.strip(), time.time() - t))
    exp_dem = sum(-w for i, w in enumerate(W) if w < 0 and i != bot)
    assert dem == exp_dem

    # Python-int re-check of the flow (independent of Dinic's bookkeeping)
    net = [0] * len(nc)
    neg = 0
    for u, v, f_ in zip(au, av, fl):
        if f_ < 0:
            neg += 1
        net[u] -= f_
        net[v] += f_
    viol = [i for i in range(len(nc)) if i != bot and net[i] > W[i]]
    if neg == 0 and not viol:
        log("RESULT: VERIFIED. Flow f >= 0 on all %d arcs (each arc finer -> coarser by construction), "
            "in(x) - out(x) <= W_x for all %d nodes x != bottom (Python ints). Hence for every up-set U "
            "of NC(12) without bottom, sum_U (P - Q) >= 2^-58 sum_U W >= 0; U = NC(12) gives 0."
            % (M, len(nc) - 1))
        ok = True
    else:
        # the min cut: residual-reachable set from s is an up-set U with sum_U W < 0
        U = [i for i in range(len(nc)) if reach[i]]
        Us = set(U)
        assert bot not in Us
        for u, v in zip(au, av):
            assert not (u in Us and v not in Us), "cut set not an up-set"
        sW = sum(W[i] for i in U)
        rv = {i: r for r, i in idx.items() if i in Us}
        exact = sum(Fr(P.get(rv[i], 0), DP_) - Fr(Q.get(rv[i], 0), DQ) for i in U)
        log("RESULT: NOT VERIFIED. %d negative flows, %d node violations. Min cut: up-set U with "
            "|U| = %d, sum_U W = %d (= %.3e), EXACT P(U) - Q(U) = %.6e (%s)."
            % (neg, len(viol), len(U), sW, sW / 2 ** K, float(exact),
               "a genuine violation" if exact < 0 else "rounding artefact only"))
        ok = False
    ru = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    rc = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
    log("peak RSS: python %.0f MB, largest child %.0f MB" % (ru / 1024, rc / 1024))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
