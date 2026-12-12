#!/usr/bin/env python3
"""claude_indep_b4x3_m2_claude.py -- adds (4,8^2) B4x3 upper-bound cases to the independent checker
claude_indep_subst.py (Lane 8, 2026-11-26; unchanged) and writes its input file for claude_indep_check.c.

The parameters are copied from the CERT line of the B4x3 run (machine 2, 2026-11-28); everything else (geometry,
exact unit laws, crit sign, gluing, NC(14), weights, max-flow, flow re-check) is the independent code's own.
Cases:
  488B4x3up       p* = 3426351/5000000 (= 0.6852702) at (r1, r2, b, y) = (199776410157/250000000000, 217/256,
                  8823/12800, 32867/100000)  -- must certify
  488B4x3up_fail  the same with p* - 10^-7 -- control, must NOT certify
Further cases may be added with --case NAME P R1 R2 B Y OUTFILE [lower] (exact rationals; default upper).
Usage: python3 claude_indep_b4x3_m2_claude.py CASE OUTFILE   |   --case NAME P R1 R2 B Y OUTFILE [lower]
"""
import sys
import claude_indep_subst as ci

R = ("199776410157/250000000000", "217/256", "8823/12800", "32867/100000")
CASES = {"488B4x3up": ("3426351/5000000",) + R, "488B4x3up_fail": ("6852701/10000000",) + R}
if sys.argv[1] == "--case":
    name, vals, out = sys.argv[2], tuple(sys.argv[3:8]), sys.argv[8]
    kind = sys.argv[9] if len(sys.argv) > 9 else "upper"
else:
    name, out = sys.argv[1], sys.argv[2]
    vals = CASES[name]
    kind = "upper"
assert kind in ("upper", "lower")
reg = ci.c488(4, 3, *vals, kind)
print(name, reg.info)
ci.write(reg, out)
print("wrote", out, "units", len(reg.units), "boundary", len(reg.boundary))
