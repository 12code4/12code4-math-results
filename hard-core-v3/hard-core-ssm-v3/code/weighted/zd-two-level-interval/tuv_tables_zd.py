#!/usr/bin/env python3
"""Rigorous tables of t(V) = G(lam e^{-V}) and u(V) = log(1 + lam e^{-V}) at the exact grid
V_i = i * 2^-S, i = 0..N, for the two-level checker w2cert.c: upper and lower bounds of each.
Both functions are decreasing in V.  Values: arb at 160 bits, converted outward to doubles.
Z^d / interval version (zdpush, 2026-12-13): Usage: tuv_tables_zd.py P Q S OUT DMAX [PLO QLO]
  lam = P/Q (= lam_hi), optional lam_lo = PLO/QLO <= lam (interval version, notes/two-level-zd-interval.md).
  N covers V_end = max(DMAX L, log(lam/lam_lo) + DMAX log(1+lam_lo)) for every child degree n <= DMAX.
Output (little-endian doubles): header [lam_hi, L_lo, L_hi, S, N, 5, DLR, L0hi], then Tup, Tlo, Ulo, Uhi
  (each [0..N]); DLR >= log(lam/lam_lo) and L0hi >= log(1+lam_lo) are upper bounds (both 0 without lam_lo).
"""
import sys, math, struct
from flint import arb, ctx
ctx.prec = 160
def up(x):
    f = float(x.mid() + x.rad())
    while not (arb(f) >= x): f = math.nextafter(f, math.inf)
    return f
def down(x):
    f = float(x.mid() - x.rad())
    while not (arb(f) <= x): f = math.nextafter(f, -math.inf)
    return f
p, q, S, out, DMAX = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4], int(sys.argv[5])
lam = arb(p) / q
L = (1 + lam).log()
Vend = DMAX * L
DLR = 0.0; L0hi = 0.0
if len(sys.argv) > 6:
    plo, qlo = int(sys.argv[6]), int(sys.argv[7])
    assert plo * q <= p * qlo and plo > 0, "need 0 < lam_lo <= lam"
    lamlo = arb(plo) / qlo
    dlr = (lam / lamlo).log(); l0 = (1 + lamlo).log()
    DLR = up(dlr); L0hi = up(l0)
    if DLR == 0.0: DLR = 5e-324          # lam_lo = lam: keep the interval flag on (harmless)
    v2 = dlr + DMAX * l0
    N = int(math.ceil(max(up(Vend), up(v2)) * 2**S)) + 2
    assert arb(N) / 2**S > Vend and arb(N) / 2**S > v2
else:
    N = int(math.ceil(up(Vend) * 2**S)) + 2
    assert arb(N) / 2**S > Vend
step = (-(arb(1) / 2**S)).exp()          # e^{-2^-S}
T = []; U = []; Tl = []; Uh = []
x = lam                                   # x_i = lam e^{-V_i}, by repeated multiplication (ball arithmetic)
for i in range(N + 1):
    if i % 65536 == 0:                    # re-anchor to keep balls tight
        x = lam * (-(arb(i) / 2**S)).exp()
    T.append(up(x / (1 + x))); Tl.append(down(x / (1 + x)))
    U.append(down((1 + x).log())); Uh.append(up((1 + x).log()))
    x = x * step
with open(out, "wb") as f:
    f.write(struct.pack("<8d", up(lam), down(L), up(L), float(S), float(N), 5.0, DLR, L0hi))
    for arr in (T, Tl, U, Uh): f.write(struct.pack("<%dd" % (N + 1), *arr))
print("wrote", out, "N", N, "T0", T[0], "U0", U[0], "TN", T[-1])
