"""indep4 (2026-12): extra check of the DP on the actual B4x3 region: the lattice law (unit cells,
column order) and the same law from 72 bond cells in row order agree modulo two 62-bit primes;
same for the reference law (unit cells vs 84 bond cells).  usage: python3 crosscheck_b4x3.py"""
import time
from fractions import Fraction as F
from common import *
import geom488 as G

pr = primes_for(100)[:2]
for kind, par, nm in (("lat", F(6849781, 10 ** 7), "lattice p=0.6849781"),
                      ("ref", (F(415568453837, 5 * 10 ** 11), F(27061, 32000), F(43091, 64000), F(31667, 10 ** 5)), "reference (B4x3 upper params)")):
    t = time.time()
    a = region_residues(G.build_region(4, 3, kind, par, order="col"), "x_u", pr)
    b = region_residues(G.build_region_bonds(4, 3, kind, par, order="row"), "x_b", pr)
    a = {k: v for k, v in a.items() if any(v)}
    b = {k: v for k, v in b.items() if any(v)}
    log("B4x3 %s: unit cells/column order vs bond cells/row order mod %s: %d vs %d partitions, identical: %s (%.0f s)" % (nm, pr, len(a), len(b), a == b, time.time() - t))
    assert a == b
