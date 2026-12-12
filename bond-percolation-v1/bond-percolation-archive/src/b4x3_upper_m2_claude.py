#!/usr/bin/env python3
"""b4x3_upper_m2_claude.py -- (4,8^2) bond, region B4x3 (n = 14) against the wedge-T reference (488t), upper side
(lower side with --lower; the file name predates that option).

Thin driver around archimedean_regions.py (unchanged): builds the B4x3 region ONCE, then
  * evaluates solve_bound(upper, or lower with --lower) at every free-parameter point listed (";"-separated triples), and
  * optionally certifies one point exactly (archimedean_regions.certify, K = 58 exact flow check),
    starting at ceil(p * 10^digits) / 10^digits and stepping up by 10^-digits (at most 3 tries), as --certify does.
The point is that one B4x3 region build costs ~240 s and ~2.5 GB, so several evaluations share it.
Usage: python3 b4x3_upper_m2_claude.py [--lower] CBIN "x,y,z;x,y,z;..." [CERT_POINT x,y,z[@p] | best] [DIGITS]
With --lower the same is done for the lower side (best = largest p; certify starts at floor(p * 10^digits) / 10^digits
and steps down), exactly as archimedean_regions.py --certify does for kind "lower".
"""
import math, sys, time
from fractions import Fraction
import numpy as np
import archimedean_regions as ar
import kagome_regions as kr


def log(m):
    print(m, flush=True)


T0 = time.time()
kind = "upper"
if sys.argv[1] == "--lower":
    kind = "lower"
    del sys.argv[1]
better = (lambda a, b: a > b) if kind == "lower" else (lambda a, b: a < b)
cbin, pts = sys.argv[1], [p for p in sys.argv[2].split(";") if p]
cert = sys.argv[3] if len(sys.argv) > 3 else None
digits = int(sys.argv[4]) if len(sys.argv) > 4 else 7
log("b4x3_upper_m2_claude.py %s%s  (python %s, numpy %s)" % ("--lower " if kind == "lower" else "", " ".join(sys.argv[1:]), sys.version.split()[0], np.__version__))
lat = ar.LATTICES["488t"]()
reg = ar.GenRegion(lat, "B4x3")
log(reg.log)
reg.poset.check_arcs_refine()
log("  all %d arcs verified finer->coarser; region digest sha256 %s" % (reg.poset.M, reg.digest()[:32]))
solver, sk = kr.make_solver(reg.poset, "c", cbin)
cuts = [np.arange(reg.poset.N) == reg.poset.top, np.arange(reg.poset.N) != reg.poset.bottom]
best = None
for s in pts:
    s, _, known = s.partition("@")   # "x,y,z@p": a point already evaluated in an earlier run (candidate for "best" only)
    key = [ar.fstr(Fraction(x)) for x in s.split(",")]
    if known:
        log("  KNOWN %s free=%s  p=%s (earlier run)" % (kind, ",".join(key), known))
        if best is None or better(float(known), best[1]):
            best = (",".join(key), float(known))
        continue
    t0 = time.time()
    p, nfl = ar.solve_bound(reg, solver, kind, [float(x) for x in key], cuts)
    log("  EVAL %s free=%s  p=%s  flows=%d %.1fs" % (kind, ",".join(key), "%.9f" % p if p is not None else "none", nfl,
                                                       time.time() - t0))
    if p is not None and (best is None or better(p, best[1])):
        best = (",".join(key), p)
if cert == "best":   # certify the best point evaluated above, starting from its float p
    if best is None:
        log("  no point evaluated to a bound; nothing to certify")
        cert = None
    else:
        cert = "%s@%r" % best
if cert:
    cpt, _, pgiven = cert.partition("@")
    key = [ar.fstr(Fraction(x)) for x in cpt.split(",")]
    if pgiven:   # p from an earlier EVAL of the same point (the certificate itself is exact, so p only sets the start)
        p = float(pgiven)
    else:
        p, nfl = ar.solve_bound(reg, solver, kind, [float(x) for x in key], cuts)
        log("  EVAL %s free=%s  p=%.9f  flows=%d (for certificate)" % (kind, ",".join(key), p, nfl))
    sc = 10 ** digits
    pf = Fraction(math.floor(p * sc), sc) if kind == "lower" else Fraction(math.ceil(p * sc), sc)
    for _ in range(3):
        c = ar.certify(reg, solver, kind, key, pf)
        log("  CERT " + ar.fmt_cert(c))
        if c["ok"]:
            break
        pf += Fraction(-1 if kind == "lower" else 1, sc)
log("total runtime %.1fs" % (time.time() - T0))
