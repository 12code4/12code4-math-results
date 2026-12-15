#!/usr/bin/env python3
"""Rigorous tables of t(V) = G(lam e^{-V}) and u(V) = log(1 + lam e^{-V}) at the exact grid
V_i = i * 2^-S, i = 0..N, for the two-level checker w2cert.c: upper and lower bounds of each.
Both functions are decreasing in V.  Values: arb at 160 bits, converted outward to doubles.
Usage: tuv_tables.py P Q S OUT     (lam = P/Q; N = ceil(5 L 2^S) + 2, so V_N > 5 L >= deg * L)
Output (little-endian doubles): header [lam_hi, L_lo, L_hi, S, N, 4,0,0], then Tup, Tlo, Ulo, Uhi (each [0..N]).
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
p, q, S, out = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
lam = arb(p) / q
L = (1 + lam).log()
N = int(math.ceil(5 * float(L.mid()) * 2**S)) + 2
assert arb(N) / 2**S > 5 * L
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
    f.write(struct.pack("<8d", up(lam), down(L), up(L), float(S), float(N), 4.0, 0.0, 0.0))
    for arr in (T, Tl, U, Uh): f.write(struct.pack("<%dd" % (N + 1), *arr))
print("wrote", out, "N", N, "T0", T[0], "U0", U[0], "TN", T[-1])
