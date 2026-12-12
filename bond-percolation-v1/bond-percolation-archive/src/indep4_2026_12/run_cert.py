"""indep4 (2026-12): exact re-verification of substitution certificates.
usage: python3 run_cert.py CASE [CASE ...]      (cases listed in CASES below)
Each case: exact crit of the reference generator (brute force), exact lattice law P and
reference law Q on NC(n) (modular DP + CRT), Strassen dominance by integer max-flow with
W = floor(2^K w), independent integer re-check of the flow; then the control point.
Parameter values are copied from the lab's logs (see the log header of each case)."""
import sys, os, time, platform, json
from fractions import Fraction as F
from common import *

RESDIR = os.path.join(HERE, "..", "..", "results", "indep4_2026_12")
E7 = F(1, 10 ** 7)

CASES = {
    # (4,8^2) wedge-T reference; params (r1, r2, b, y)
    "488_B2x2_lower": dict(lat="488", k=2, l=2, side="lower", p=F(6535541, 10 ** 7),
                           th=(F(695753463017, 10 ** 12), F(11269, 12800), F(31, 40), F(39, 256)),
                           src="results/archimedean_488t_run38680360061.txt line 66", ctrl=[E7, 100 * E7]),
    "488_B2x2_upper": dict(lat="488", k=2, l=2, side="upper", p=F(693017, 10 ** 6),
                           th=(F(353931042023, 5 * 10 ** 11), F(2729, 3200), F(1201, 1600), F(4003, 12800)),
                           src="results/archimedean_488t_run38680360061.txt line 126", ctrl=[E7, 100 * E7]),
    "488_B3x3_lower": dict(lat="488", k=3, l=3, side="lower", p=F(6542313, 10 ** 7),
                           th=(F(465814580301, 5 * 10 ** 11), F(2801, 3200), F(1943, 3200), F(901, 6400)),
                           src="lab notes 4.1; results/archimedean_488t_run38680360061.txt line 950", ctrl=[E7]),
    "488_B4x3_upper": dict(lat="488", k=4, l=3, side="upper", p=F(6849781, 10 ** 7),
                           th=(F(415568453837, 5 * 10 ** 11), F(27061, 32000), F(43091, 64000), F(31667, 10 ** 5)),
                           src="results/b4x3_488_m2_claude/r5A.txt line 7", ctrl=[E7]),
    "488_B4x3_lower": dict(lat="488", k=4, l=3, side="lower", p=F(102229, 156250),
                           th=(F(465814580301, 5 * 10 ** 11), F(2801, 3200), F(1943, 3200), F(901, 6400)),
                           src="results/b4x3_488_m2_claude/lower/l0.txt line 5 (CERT line)", ctrl=[E7]),
}


def fr(x):
    """short form of an exact rational: decimal value and size"""
    return "%.6e (exact rational, %d/%d digits)" % (float(x), len(str(abs(x.numerator))), len(str(x.denominator)))


def machine():
    return "cloud container, %d cores (%s), python %s" % (os.cpu_count(), platform.machine(), platform.python_version())


def run_case(name, out):
    c = CASES[name]
    t0 = time.time()

    def P_(*a):
        s = " ".join(str(x) for x in a)
        print(s, flush=True)
        out.write(s + "\n")
        out.flush()
    P_("# indep4 re-check, case %s, %s" % (name, time.strftime("%Y-%m-%d %H:%M:%S UTC", time.gmtime())))
    P_("# machine:", machine())
    P_("# parameters copied from:", c["src"])
    side = c["side"]
    p = c["p"]
    if c["lat"] == "488":
        import geom488 as G
        k, l = c["k"], c["l"]
        r1, r2, b, y = c["th"]
        P_("lattice (4,8^2) bond, region B%dx%d (%d units), side %s" % (k, l, k * l, side))
        P_("p* = %s = %.10f" % (p, float(p)))
        P_("reference wedge-T: r1 = %s, r2 = %s, b = %s, y = %s" % (r1, r2, b, y))
        crit, mu = G.crit_bruteforce(r1, r2, b, y)
        assert crit == G.crit_closed(r1, r2, b, y)
        P_("crit = mu_ABC - mu_0 = %s ~ %.6e  (brute force over 2^7 generator states; equals Entry 7 closed form)" % (crit, float(crit)))
        P_("mu (partitions of (A,B,C) as RGS): " + ", ".join("%s %.9f" % (r, float(v)) for r, v in sorted(mu.items())))
        regP = G.build_region(k, l, "lat", p)
        regQ = G.build_region(k, l, "ref", (r1, r2, b, y))
        n = len(regP.boundary)
        assert regP.boundary == regQ.boundary
        mk = lambda pp: G.build_region(k, l, "lat", pp)
    else:
        import geom4612 as H
        P_("lattice (4,6,12) bond, region F (3 A-units + 3 B-hexagons), side %s" % side)
        P_("p* = %s = %.10f" % (p, float(p)))
        crit, mu, regQ, desc = H.reference_from_case(c)
        for d in desc:
            P_(d)
        P_("crit = mu_ABC - mu_0 = %s ~ %.6e  (exact, brute force over the generator)" % (crit, float(crit)))
        P_("mu: " + ", ".join("%s %.9f" % (kk, float(v)) for kk, v in mu))
        regP = H.build_region_F("lat", p)
        n = len(regP.boundary)
        assert regP.boundary == regQ.boundary
        mk = lambda pp: H.build_region_F("lat", pp)
    ok_crit = crit < 0 if side == "lower" else crit > 0
    P_("crit sign required: %s 0 -> %s" % ("<" if side == "lower" else ">", "OK" if ok_crit else "FAILS"))
    if not ok_crit:
        P_("RESULT: NOT VERIFIED (crit has the wrong sign)")
        return
    P_("boundary: n = %d vertices, cyclic order (identical for lattice and reference): %s" % (n, regP.boundary))
    t1 = time.time()
    Ql, DQ, iq = region_law(regQ, name + "_Q")
    P_("reference law Q: %d partitions in support, DP peak %d states, %.1f s, denominator %d bits" % (len(Ql), iq["peak_states"], iq["glue_seconds"], gmpy2.mpz(DQ).bit_length()))
    Pl, DP, ip = region_law(regP, name + "_P")
    P_("lattice law P:   %d partitions in support, DP peak %d states, %.1f s, denominator %d bits" % (len(Pl), ip["peak_states"], ip["glue_seconds"], gmpy2.mpz(DP).bit_length()))
    P_("sum P = sum Q = 1 exactly (asserted); all support partitions found in NC(%d) (asserted)" % n)
    res = dominance(Pl, DP, Ql, DQ, n, side, name)
    P_("Strassen flow (%s: %s), K = %d, bottom pinned: %s" % (side, "P <=_st Q, w = Q - P" if side == "lower" else "P >=_st Q, w = P - Q", K, res["flow_line"]))
    if res["feasible"]:
        P_("flow re-check (numpy int64, exact Python-int overflow guard: sum of arc flows = %d < 2^62): %d violations; arcs carrying flow re-verified finer->coarser" % (res["flow_total"], res["recheck_violations"]))
        P_("W sha256[:16] %s, flow sha256[:16] %s" % (res["W_sha"], res["flow_sha"]))
    else:
        P_("min-cut up-set: %d nodes, sum W = %d, exact sum_U w = %s" % (res["cut_size"], res["cut_sum_W"], fr(res["cut_exact_deficit"])))
    verdict = res["verified"]
    P_("RESULT at p* = %s: %s  (%.1f s)" % (p, "VERIFIED" if verdict else "NOT VERIFIED", time.time() - t0))
    # ---- controls: same reference, p moved in the wrong direction
    for dlt in c["ctrl"]:
        pc = p + dlt if side == "lower" else p - dlt
        t2 = time.time()
        Pc, DPc, ipc = region_law(mk(pc), name + "_Pc")
        rc = dominance(Pc, DPc, Ql, DQ, n, side, name + "_c")
        if rc["feasible"]:
            P_("CONTROL p = %s (%.10f): VERIFIED  <-- control did not fail" % (pc, float(pc)))
        else:
            P_("CONTROL p = %s (%.10f): NOT VERIFIED (as required); min-cut up-set U (%d nodes) with exact sum_U w = %s, sum_U W = %d (%.1f s)" % (
                pc, float(pc), rc["cut_size"], fr(rc["cut_exact_deficit"]), rc["cut_sum_W"], time.time() - t2))
    pm = peak_mem_gb()
    P_("runtime %.1f s; peak RSS: python %.2f GB, largest child (glue/ncflow) %.2f GB" % (time.time() - t0, pm[0], pm[1]))
    P_("sources sha256: " + json.dumps(sha_sources()))


if __name__ == "__main__":
    os.makedirs(RESDIR, exist_ok=True)
    for name in sys.argv[1:]:
        if name.startswith("4612") and name not in CASES:
            import geom4612
            CASES.update(geom4612.CASES)
        suffix = os.environ.get("INDEP4_LOG_SUFFIX", "")
        with open(os.path.join(RESDIR, name + suffix + ".log"), "w") as out:
            run_case(name, out)
