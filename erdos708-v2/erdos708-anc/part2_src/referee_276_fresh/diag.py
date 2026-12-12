#!/usr/bin/env python3
"""Referee 276 fresh: exact margins on one piece (for the hand check in the report).
  diag.py c n D table j T lam   -> C1 sup values and C2 (i), (ii) margins per sub-piece (rational enclosures)
"""
import sys
from fractions import Fraction as F
import d4p_ref as R
from ri import I, isqrt_I

c, n, D, tab, j, T, lam = F(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), R.load_table(sys.argv[4]), \
    int(sys.argv[5]), F(sys.argv[6]), F(sys.argv[7])
row = R.Row(c, n, D, tab, R.RB)
print(f"n={n} c={c} M0={row.M} kmax={row.kmax} yo={float(row.yo):.6f} tau={float(row.tau):.6f} A={row.A} m0={row.m0}")
print(f"piece {j}: Y_j={float(row.Y(j)):.6f} Y_j+1={float(row.Y(j+1)):.6f} rho_j={row.rho(j)} klo_j={float(row.klo(j)):.4f}"
      f" empty={row.empty(j)} P5={row.p5(j)} S={row.S_ok(j)}")
X = 1 / T
for name, opts in row.c1_funcs(j):
    for oi, opt in enumerate(opts):
        for k in (row.klo(j), F(row.kmax)):
            sup = row.supq(*opt(I.c(k)), X)
            print(f"  C1 {name} opt{oi} k={float(k):.3f}: sup f <= {float(sup):.6f}")
dl, rp, E, U, b = row.c2_params(T, lam)
lo, top = row.c2_range(j, T)
print(f"  C2 range [{float(lo):.4f}, {float(top):.4f}]  delta={dl} rho'={rp} E={E} U={U} b={b}")
Tk = T * row.kmax + 4
for i in range(R.SUB):
    ya = lo + (top - lo) * F(i, R.SUB)
    yb = lo + (top - lo) * F(i + 1, R.SUB)
    Ya = row.A * (Tk - ya)
    Yb = row.A * (Tk - yb)
    Za, Zb = Ya + 2 * rp * ya, Yb + 2 * rp * yb
    psi = I(row.psi(max(Za.lo, Zb.lo)), row.psi(max(Za.hi, Zb.hi))) / (2 * row.M)
    yh = I(min(row.tau, Ya.lo), min(row.tau, Ya.hi))
    val = dl * isqrt_I(I.c(row.M) / yh) * (1 - rp * yh * yb / row.M)
    print(f"  sub {i}: Ybar(ya) in {Ya}, (i) Psi/2M in {psi} (<1 needed), (ii) lhs in {val} (>= E = {E} needed)")
rowF = R.Row(c, n, D, tab, R.FB)
print("  certify_piece (own search):", R.certify_piece(rowF, row, j))
