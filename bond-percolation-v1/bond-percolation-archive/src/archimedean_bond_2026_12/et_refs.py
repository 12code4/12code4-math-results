"""(3^3,4^2) references that reduce exactly to solved lattices (Claude, 2026-12-07).
Lattice: T-cells, square rows = even j (no BC), triangle rows = odd j.
L1 (lower): even rows (h0, 1, 0): the square verticals are certain, so each square row merges into
   one line; result = anisotropic triangular lattice with H = 1-(1-h0)(1-h1), verticals c, diagonals y.
U1 (upper): even rows (0, v, 0): line-2m horizontals deleted; result = 3-terminal generator on the
   triangular hyperlattice of odd lines: edge A'B' (h1) + star with arms c (A'), y (B'), v (C')."""
from fractions import Fraction as F
from gen import crit_L1, crit_U1

def solve_linear(fn, lo_val=F(0), hi_val=F(1)):
    """fn multilinear in x: return root of fn(x) = 0 (exact)."""
    f0, f1 = fn(lo_val), fn(hi_val)
    return lo_val - f0 * (hi_val - lo_val) / (f1 - f0)

def ref_L1(h0, h1, c, den=10**10):
    y = solve_linear(lambda t: crit_L1(h0, h1, c, t))
    y = F((y * den).__floor__() - 1, den)
    assert 0 <= y <= 1 and crit_L1(h0, h1, c, y) < 0
    return (lambda i, j: (h0, F(1), F(0)) if j % 2 == 0 else (h1, c, y)), y

def ref_U1(h1, c, y, den=10**10):
    v = solve_linear(lambda t: crit_U1(h1, c, y, t))
    v = F((v * den).__ceil__() + 1, den)
    assert 0 <= v <= 1 and crit_U1(h1, c, y, v) > 0
    return (lambda i, j: (F(0), v, F(0)) if j % 2 == 0 else (h1, c, y)), v
