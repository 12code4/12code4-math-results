"""Front end: k x l block of T-cells for a pattern; writes input for claude_indep_check.c.
Unit = one cell {A,B,C}; lattice law P from the pattern's kept edges at bond prob p;
reference law Q = homogeneous generator with edge probs (a, c, y) on (AB, AC, BC).
Reference status: crit = a + c + y - a c y - 1  (BR Cor. 2.3: < 0 subcritical, > 0 supercritical).
(Claude, 2026-12-07)"""
from fractions import Fraction as F
import sys
import patterns as P
from find_patterns import make_pat

PARTS = [(0, 0, 0), (0, 0, 1), (0, 1, 0), (0, 1, 1), (0, 1, 2)]   # ABC, AB|C, AC|B, A|BC, A|B|C

def cell_law(al, ga, de):
    """Exact law over PARTS for edges AB=al, AC=ga, BC=de (probabilities)."""
    na, ng, nd = 1 - al, 1 - ga, 1 - de
    abc = al * ga + al * de + ga * de - 2 * al * ga * de
    return [abc, al * ng * nd, ga * na * nd, de * na * ng, na * ng * nd]

def crit(a, c, y):
    return a + c + y - a * c * y - 1

def get_pattern(name):
    if name == "et": return P.ET
    if name == "sh": return P.SH
    if name == "ss":  # snub square, torus 2x4 from find_patterns.py
        return dict(make_pat(2, 4, {(0, 0, 1), (0, 2, 2), (1, 0, 2), (1, 2, 1)}), name="3^2.4.3.4")
    if name == "ss42":
        return dict(make_pat(4, 2, {(0, 0, 0), (1, 1, 2), (2, 1, 0), (3, 0, 2)}), name="3^2.4.3.4")
    raise KeyError(name)

def block(k, l, ox=0, oy=0):
    vid = lambda x, y: x + (k + 1) * y
    cells = [(i, j) for j in range(l) for i in range(k)]
    bnd = [(x, 0) for x in range(k + 1)] + [(k, y) for y in range(1, l)] + \
          [(x, l) for x in range(k - 1, -1, -1)] + [(0, y) for y in range(l - 1, 0, -1)]
    return cells, [vid(*v) for v in bnd], vid

def write_input(path, pat, k, l, p, a, c, y, kind, ox=0, oy=0, K=58):
    assert k % pat["PX"] == 0 and l % pat["PY"] == 0, "block must be a union of periods"
    cells, bnd, vid = block(k, l)
    Q = cell_law(a, c, y)
    with open(path, "w") as f:
        f.write(f"KIND {kind}\nK {K}\nB {len(bnd)} " + " ".join(map(str, bnd)) + "\n")
        f.write(f"U {len(cells)}\n")
        for (i, j) in cells:
            kp = pat["keep"](i + ox, j + oy)
            Pl = cell_law(*(p if t else F(0) for t in kp))
            f.write(f"T 3 {vid(i, j)} {vid(i + 1, j)} {vid(i, j + 1)}\nL 5\n")
            for part, x, q in zip(PARTS, Pl, Q):
                f.write(" ".join(map(str, part)) + f" {dec(x)} {dec(q)}\n")

def dec(x, digits=40):
    """x >= 0 rounded down to `digits` significant decimal digits (relative error < 1e-39)."""
    x = F(x)
    if x == 0: return "0"
    assert x > 0
    e = 0
    while x * F(10) ** (digits - 1 - e) >= F(10) ** digits: e += 1
    while x * F(10) ** (digits - 1 - e) < F(10) ** (digits - 1): e -= 1
    m = (x.numerator * F(10) ** (digits - 1 - e)).__floor__() if False else None
    sc = F(10) ** (digits - 1 - e)
    m = (x * sc).numerator // (x * sc).denominator
    return f"{m}e{e - digits + 1}"
