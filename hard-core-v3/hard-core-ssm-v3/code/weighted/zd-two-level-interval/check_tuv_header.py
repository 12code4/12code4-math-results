#!/usr/bin/env python3
"""Check the interval header of a tuv table from tuv_tables_zd.py against lam_hi = P/Q, lam_lo = PLO/QLO
(referee 2026-12-13, fix 2: w2cert_zd reads lam_lo only through the header).  arb at 200 bits.
Usage: check_tuv_header.py TUV P Q PLO QLO DMAX"""
import sys, struct, math
from flint import arb, ctx
ctx.prec = 200
fn, P, Q, PLO, QLO, D = sys.argv[1], *map(int, sys.argv[2:7])
h = struct.unpack("<8d", open(fn, "rb").read(64))
lam, lamlo = arb(P) / Q, arb(PLO) / QLO
ok = True
ok &= arb(h[0]) >= lam and arb(math.nextafter(h[0], 0)) < lam           # lam_hi = up(P/Q)
ok &= h[5] == 5.0
ok &= arb(h[6]) >= (lam / lamlo).log()                                    # DLR >= log(lam/lam_lo)
ok &= arb(h[7]) >= (1 + lamlo).log()                                      # L0hi >= log(1+lam_lo)
L = (1 + lam).log(); N = int(h[4]); S = int(h[3])
ok &= arb(N) / 2**S > D * L and arb(N) / 2**S > (lam / lamlo).log() + D * (1 + lamlo).log()
print(fn, "lam_hi", h[0], "DLR", h[6], "L0hi", h[7], "N", N, "->", "OK" if ok else "BAD")
sys.exit(0 if ok else 1)
