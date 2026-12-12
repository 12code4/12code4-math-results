# hall19: shared setup. The lab's problem directory is taken from the environment variable ERDOS708
# (= <repo>/problems/erdos-708); nothing is hard-coded. Lab modules are imported read-only, bytecode writing off.
import os, sys
sys.dont_write_bytecode = True
ROOT = os.environ.get('ERDOS708')
if not ROOT or not os.path.isdir(ROOT):
    raise SystemExit('set ERDOS708 to the problems/erdos-708 directory of the lab repo')
THM15 = os.path.join(ROOT, 'src', 'hall_dec3', 'thm15')
if THM15 not in sys.path: sys.path.insert(0, THM15)
import ref18 as R          # hall18 second checker: interval class I, Psi, quad_lt1, eta_w, AND, lt, le, imax, imin
from fractions import Fraction as F

# Upper limits left by the earlier theorems: (C, n0) means "every M >= C n^2 is closed for n >= n0".
# Sources (JOURNAL.md): Thm 1 (S8) C = 4 all n >= 4; Thm 2 (S9); Thm 3 (S10); Thm 4 (S11); Thm 5 (S12);
# Thm 7 (S14, full 24-row table of notes/hall-below1p44n2-thm7-claude-2026-12-03.md); Thm 10 now (S23).
UPTAB = [
 ('Thm1', F(4), 4),
 ('Thm2', F(39, 10), 4), ('Thm2', F(15, 4), 5), ('Thm2', F(7, 2), 11), ('Thm2', F(13, 4), 45), ('Thm2', F(16, 5), 71),
 ('Thm2', F(31, 10), 291), ('Thm2', F(61, 20), 1181),
 ('Thm3', F(7, 2), 9), ('Thm3', F(13, 4), 12), ('Thm3', F(3), 20), ('Thm3', F(11, 4), 37), ('Thm3', F(5, 2), 79),
 ('Thm3', F(9, 4), 324), ('Thm3', F(21, 10), 2031),
 ('Thm4', F(5, 2), 90), ('Thm4', F(9, 4), 222), ('Thm4', F(21, 10), 489), ('Thm4', F(2), 1056),
 ('Thm5', F(3), 12), ('Thm5', F(5, 2), 27), ('Thm5', F(9, 4), 50), ('Thm5', F(21, 10), 76), ('Thm5', F(2), 105),
 ('Thm5', F(19, 10), 153), ('Thm5', F(9, 5), 245), ('Thm5', F(7, 4), 330), ('Thm5', F(17, 10), 462),
 ('Thm5', F(33, 20), 667), ('Thm5', F(8, 5), 1266),
 ('Thm7', F(3), 11), ('Thm7', F(5, 2), 26), ('Thm7', F(2), 105), ('Thm7', F(7, 4), 212), ('Thm7', F(8, 5), 423),
 ('Thm7', F(31, 20), 464), ('Thm7', F(3, 2), 507), ('Thm7', F(29, 20), 558), ('Thm7', F(23, 16), 580),
 ('Thm7', F(71, 50), 593), ('Thm7', F(7, 5), 619), ('Thm7', F(11, 8), 655), ('Thm7', F(27, 20), 692),
 ('Thm7', F(13334, 10000), 721), ('Thm7', F(13, 10), 780), ('Thm7', F(5, 4), 872), ('Thm7', F(6, 5), 970),
 ('Thm7', F(23, 20), 1236),
 ('Thm10', F(99, 100), 572), ('Thm10', F(95, 100), 652), ('Thm10', F(9, 10), 777), ('Thm10', F(85, 100), 940),
 ('Thm10', F(4, 5), 1152), ('Thm10', F(77, 100), 1297),
]
def ceilF(x): return -((-x.numerator) // x.denominator)
def mup(n):
    """least M such that every M' >= M is closed by Theorems 1-10 as tabulated; returns (M_up, source, C)."""
    best = None
    for src, C, n0 in UPTAB:
        if n >= n0:
            m = ceilF(C * n * n)
            if best is None or m < best[0]: best = (m, src, C)
    return best
SMALL_N_DONE = 14     # g(n) <= 2n for n <= 14 (Entry S3, computer-assisted)
