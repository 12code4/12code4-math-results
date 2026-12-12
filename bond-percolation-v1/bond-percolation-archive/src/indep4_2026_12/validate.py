"""indep4 (2026-12): validation of the engine on small cases (run before trusting it).
usage: python3 validate.py [488|flow|4612|all]"""
import sys, random, time
from fractions import Fraction as F
import gmpy2
from common import *
import geom488 as G


def law_from_glue(reg, tag):
    law, D, info = region_law(reg, tag)
    return {k: F(int(v), int(D)) for k, v in law.items()}, info


def val_488():
    log("== (4,8^2) geometry")
    cnt, bad = G.lattice_faces_check()
    log("  lattice faces: %d inner vertices checked, %d not of type (4,8,8)" % (cnt, bad))
    assert bad == 0 and cnt > 100
    rc = G.reference_generator_check()
    log("  reference = disjoint union of wedge generators:", rc)
    assert rc["missing"] == 0 and rc["noncentre_shared"] == 0 and rc["centres_in_3"]
    for (k, l) in [(1, 1), (2, 2), (3, 2), (3, 3), (4, 3), (3, 4)]:
        bl, _, _ = G.boundary_of(k, l, "lat")
        br, _, _ = G.boundary_of(k, l, "ref")
        assert bl == br, "lattice and reference boundaries differ"
        cl, cr = G.cyclic_order(bl), G.cyclic_order(br)
        assert cl == cr
        log("  B%dx%d: n=%d boundary vertices, identical for lattice and reference, same cyclic order; translates edge-disjoint" % (k, l, len(bl)))
        assert len(bl) == 2 * (k + l)
    log("== wedge generator crit: brute force vs closed form (Entry 7)")
    rnd = random.Random(1)
    for _ in range(20):
        r1, r2, b, y = [F(rnd.randint(1, 999), 1000) for _ in range(4)]
        cb, _ = G.crit_bruteforce(r1, r2, b, y)
        assert cb == G.crit_closed(r1, r2, b, y)
        cb0, _ = G.crit_bruteforce(r1, r2, b, F(0))
        assert cb0 == 2 * b * r1 * r2 - 1  # y=0: plain Z^2 star reference, r1 b r2 = 1/2
        cbK, _ = G.crit_bruteforce(F(1), F(1), b, F(0))
        assert cbK == 2 * b - 1  # Kesten
    log("  20 random rational points: equal; y=0 gives 2 r1 b r2 - 1; r1=r2=1,y=0 gives 2b-1 (Z^2, p_c=1/2)")
    log("== region law: glue DP vs brute force")
    p = F(6542313, 10 ** 7)
    th = (F(465814580301, 5 * 10 ** 11), F(2801, 3200), F(1943, 3200), F(901, 6400))
    for (k, l) in [(1, 1), (2, 1), (1, 2)]:
        for kind, par in (("lat", p), ("ref", th)):
            reg = G.build_region(k, l, kind, par)
            gl, _ = law_from_glue(reg, "v_%s_%d%d" % (kind, k, l))
            es = G.region_edges(k, l, kind, par)
            verts = sorted({v for e in es for v in e[:2]})
            bf = bond_law(verts, es, reg.boundary)
            bf = {pack(r): pr for r, pr in bf.items()}
            assert gl == bf, (k, l, kind)
            assert all(is_noncrossing(unpack(x, len(reg.boundary))) for x in bf)
            log("  B%dx%d %s: %d partitions, glue == brute force over all 2^%d bond states (exact)" % (k, l, kind, len(bf), len(es)))
    for kind, par in (("lat", p), ("ref", th)):
        reg = G.build_region(2, 2, kind, par)
        gl, _ = law_from_glue(reg, "v_%s_22" % kind)
        bf = compose_law([(ts, law) for ts, law in reg.cells], reg.boundary)
        bf = {pack(r): pr for r, pr in bf.items()}
        assert gl == bf
        log("  B2x2 %s: %d partitions, glue == direct enumeration over all %d unit-partition tuples (exact)" % (kind, len(bf), 14 ** 4))
    for (k, l) in [(3, 2), (3, 3)]:
        for kind, par in (("lat", p), ("ref", th)):
            a, _ = law_from_glue(G.build_region(k, l, kind, par, order="col"), "v_u")
            b, info = law_from_glue(G.build_region_bonds(k, l, kind, par, order="row"), "v_b")
            assert a == b
            log("  B%dx%d %s: unit cells (column order) == bond cells (row order), %d partitions, exact" % (k, l, kind, len(a)))


def val_flow():
    log("== Strassen flow vs brute force over all up-sets of NC(4), NC(5)")
    rnd = random.Random(7)
    for n in (4, 5):
        nodes, arcs, index, bottom, _, _ = nc_poset(n)
        N = len(nodes)
        agree = 0
        ties = 0
        nver = nneg = 0
        for trial in range(60 if n == 4 else 12):
            D = 10 ** 6
            Pn = [rnd.randint(0, 50) for _ in range(N)]
            # Q: push some mass of P upward along random arcs (dominating) or random
            Qn = list(Pn)
            if trial % 3:
                for _ in range(20):
                    a, b = arcs[rnd.randrange(len(arcs))]
                    m = min(Qn[a], rnd.randint(0, 5))
                    Qn[a] -= m
                    Qn[b] += m
                if trial % 3 == 2:  # small perturbation that may break dominance
                    i, j = rnd.randrange(N), rnd.randrange(N)
                    if Qn[i] > 0:
                        Qn[i] -= 1
                        Qn[j] += 1
            else:
                Qn = [rnd.randint(0, 50) for _ in range(N)]
                Qn[0] += sum(Pn) - sum(Qn)
                if Qn[0] < 0:
                    continue
            SP, SQ = sum(Pn), sum(Qn)
            Pl = {int(nodes[i]): gmpy2.mpz(Pn[i]) for i in range(N) if Pn[i]}
            Ql = {int(nodes[i]): gmpy2.mpz(Qn[i]) for i in range(N) if Qn[i]}
            res = dominance(Pl, SP, Ql, SQ, n, "lower", "vt")
            Pf = {k: F(int(v), SP) for k, v in Pl.items()}
            Qf = {k: F(int(v), SQ) for k, v in Ql.items()}
            best, nup = bruteforce_upsets(Pf, Qf, n)
            # soundness: verified => all up-sets >= 0; strict margin => verified;
            # exact ties (best == 0) may be rejected by the conservative rounding.
            if res["verified"]:
                assert best >= 0, (n, trial, best, res)
            if best > 0:
                assert res["verified"], (n, trial, best, res)
            if best < 0:
                assert res["cut_exact_deficit"] < 0 and res["cut_exact_deficit"] >= best
            if best == 0 and not res["verified"]:
                ties += 1
                assert res["cut_exact_deficit"] == 0
            nver += res["verified"]
            nneg += best < 0
            agree += 1
        log("  NC(%d): %d random cases consistent with brute force over all %d up-sets (%d verified, %d with a negative up-set correctly rejected, %d exact ties rejected by rounding, as designed)" % (n, agree, nup, nver, nneg, ties))


if __name__ == "__main__":
    what = sys.argv[1] if len(sys.argv) > 1 else "all"
    t0 = time.time()
    if what in ("flow", "all"):
        val_flow()
    if what in ("488", "all"):
        val_488()
    if what in ("4612", "all"):
        import validate4612
        validate4612.run()
    log("validation done in %.1f s" % (time.time() - t0))
