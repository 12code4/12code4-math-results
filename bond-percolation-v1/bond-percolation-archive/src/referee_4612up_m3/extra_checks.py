#!/usr/bin/env python3
"""Extra referee checks (machine 3), each a second route to a number used by ref4612up.py:

 (1) Q by a different decomposition: each B-hexagon's three pieces composed by brute force into one
     cell on its 6 corners (125 outcome triples), cores as cells, ring started at a different unit;
     compared mod 3 primes with Q from ref4612up's decomposition (3 cores + 9 piece cells).
 (2) the generator law mu by celldp (core + 3 pieces, boundary = the 3 centres) vs the brute force
     in crit_exact (mod 3 primes).
 (3) the "structural" state count of a tile-level gluing that offers every A-tile the union of
     lattice and reference A-partitions (132) and every B-tile the union of lattice and reference
     B-partitions: to test the explanation of the engine's 197726 final states vs 196634.

usage: python3 extra_checks.py CERT.json
"""
from __future__ import annotations

import itertools
import os
import subprocess
import sys
import time
from fractions import Fraction as Fr

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import geom  # noqa: E402
import ref4612up as R  # noqa: E402

BIN, TMP = R.BIN, R.TMP


def dp_residues(path, vl, bd, cells, ps):
    R.write_dp(path, vl, bd, cells, ps)
    with open(path) as fi:
        pr = subprocess.run([os.path.join(BIN, "celldp")], stdin=fi, capture_output=True, text=True)
    assert pr.returncode == 0, pr.stderr[-500:]
    out = {}
    for line in pr.stdout.splitlines():
        a, b = line.split(":")
        out[tuple(int(v) for v in a.split())] = [int(v) for v in b.split()]
    return out, pr.stderr.splitlines()[-1]


def b_composite(b, pnum):
    """Brute-force law of the partition of b's 6 corners from its 3 pieces (through the centre)."""
    pcs = [geom.piece_vertices(a, b) for _, a in geom.nbrs(b)]
    corners = [geom.corner(b, k) for k in range(6)]
    allv = corners + [("c",) + b]
    vid = {v: i for i, v in enumerate(allv)}
    law = {}
    for combo in itertools.product(range(5), repeat=3):
        links, w = [], 1
        for pv, o in zip(pcs, combo):
            rr = R.PIECE_RGS[o]
            w *= pnum[o]
            ids = [vid[v] for v in pv]
            links += [(ids[i], ids[j]) for i in range(3) for j in range(i) if rr[i] == rr[j]]
        comp = R.components(len(allv), links)
        r = R.rgs([comp[vid[c]] for c in corners])
        law[r] = law.get(r, 0) + w
    return corners, law


def main():
    cert = sys.argv[1]
    t0 = time.time()
    ps = R.primes_below(1 << 61, 3)
    d, xn, xd, parts, pc = R.load_cert(cert)
    F, bd, _ = geom.check_tiling()
    p = Fr(d["p"])
    lat_cells, _, ref_cells, DP_, DQ = R.build(F, bd, d, xn, xd, parts, pc, p)
    pnum = [int(v * 10 ** 12) for v in pc]

    # (1) Q two ways
    Q1, s1 = dp_residues(os.path.join(TMP, "x_Q1.txt"), R.vlist_of(ref_cells), bd, ref_cells, ps)
    ring = F.sites[1:] + F.sites[:1]          # start at an A-unit this time
    cells2 = []
    for s in ring:
        if s[0] == "A":
            verts, law = R.core_law(s, d, xn, parts)
            cells2.append((verts, sorted(law.items())))
        else:
            corners, law = b_composite(s, pnum)
            assert sum(law.values()) == 10 ** 36
            cells2.append((corners, sorted(law.items())))
    Q2, s2 = dp_residues(os.path.join(TMP, "x_Q2.txt"), R.vlist_of(cells2), bd, cells2, ps)
    nz1 = {r: v for r, v in Q1.items() if any(v)}
    nz2 = {r: v for r, v in Q2.items() if any(v)}
    assert nz1 == nz2, "Q differs between decompositions"
    print("(1) Q: 12 cells (cores + pieces) vs 6 cells (cores + brute-force B composites, ring rotated): "
          "%d partitions, residues mod 3 primes identical [%s | %s]" % (len(nz1), s1, s2))

    # (2) generator law by celldp
    a = ("A", 0, 0)
    verts, law = R.core_law(a, d, xn, parts)
    nb = geom.nbrs(a)
    pieces = [geom.piece_vertices(a, b) for _, b in nb]
    terms = [pv[2] for pv in pieces]
    gcells = [(verts, sorted(law.items()))] + [(list(pv), list(zip(R.PIECE_RGS, pnum))) for pv in pieces]
    G, _ = dp_residues(os.path.join(TMP, "x_G.txt"), R.vlist_of(gcells), terms, gcells, ps)
    crit, mu = R.crit_exact(d, xn, xd, parts, pc)
    name = {(0, 0, 0): "ABC", (0, 0, 1): "AB|C", (0, 1, 0): "AC|B", (0, 1, 1): "BC|A", (0, 1, 2): "none"}
    D4 = 10 ** 48
    for r, res in G.items():
        v = mu[name[r]] * D4
        assert v.denominator == 1
        assert res == [int(v) % q for q in ps], ("generator mismatch", r)
    assert len(G) == 5
    print("(2) generator law by celldp == brute-force mu (5 partitions, mod 3 primes)")

    # (3) structural count with mixed tiles
    mixed = []
    for s in F.sites:
        if s[0] == "A":
            verts, law = R.core_law(s, d, xn, parts)
            lat = dict(next(c for c in lat_cells if c[0] == verts)[1])
            sup = set(law) | set(lat)
            mixed.append((verts, [(r, 1) for r in sorted(sup)]))
        else:
            corners, law = b_composite(s, pnum)
            lat = dict(next(c for c in lat_cells if c[0] == corners)[1])
            sup = set(law) | set(lat)
            print("    B-tile partitions: lattice %d, reference %d, union %d" % (len(lat), len(law), len(sup)))
            mixed.append((corners, [(r, 1) for r in sorted(sup)]))
    Mx, sm = dp_residues(os.path.join(TMP, "x_M.txt"), R.vlist_of(mixed), bd, mixed, ps[:1])
    print("(3) tile gluing with union-of-support tiles: %d final structural states [%s]" % (len(Mx), sm))
    print("total %.1fs" % (time.time() - t0))


if __name__ == "__main__":
    main()
