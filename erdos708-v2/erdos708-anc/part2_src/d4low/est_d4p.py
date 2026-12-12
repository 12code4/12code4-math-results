# d4low [heuristic]: band-threshold function N(c') on [0.55, 0.6] with row D4P, to feed below23/est_open.py unchanged.
# N(c') = max( X6-type (certified values interpolated, as d4l/est_d4l.py),
#              D3Lv float n0 (d4l.py's checker-A float prefilter, D3Lv row constants as est_d4l.py),
#              min( K4 (closed form), max( D4P float n0, HS4L exact (poly.py: M^3 >= 8 n (2n-1)^4 at M = ceil(c'n^2)) ) ) ).
# The X6 / D3Lv / K4 parts copy est_d4l.py (which runs its grid at import, so it is not imported).
# D4P float n0: least n with every non-empty piece having a float candidate (d4p_A.fl_piece), by bisection
# (assumes upward closure in n; true on the certified sweep at 0.55).  Floats only: every number is an estimate.
# usage: est_d4p.py   -> table, then "c:N,..." on the last line
import sys, math
sys.dont_write_bytecode = True
sys.path.insert(0, '/path/to/erdos-708/src/hall_dec3/d4low')
from fractions import Fraction as F
import d4p_A as P
sys.argv = [sys.argv[0], 'D4L']
sys.path.insert(0, '/path/to/erdos-708/src/hall_dec3/d4l')
import d4l
A = d4l.A
A.ROWS['D3Lv'] = dict(q=3, dl=F(4, 15), u=8, e=7, kex=1, cV=F(20, 21), kap=5, vvt=F(20, 31), ycap=F(31, 21), kc=(F(8, 3), 6), cmin=F(16, 31))
def bis(ok, lo, hi):
    if not ok(hi): return math.inf
    if ok(lo): return lo
    a, b = lo, hi
    while b - a > 1:
        m = (a + b) // 2
        if ok(m): b = m
        else: a = m
    return b
def d3_n0(c):
    A.setrow('D3Lv'); return bis(lambda n: bool(A.fl_cands(c, n, maxc=1)), 60, 200000)
def d4p_ok(c, n):
    p = P.base(c, n)
    for pc in P.pieces(p):
        e, klo = P.empty(p, pc)
        if klo.mid() >= p['kmax'].mid(): continue
        if not P.fl_piece(p, pc, maxT=1): return False
    return True
def d4p_n0(c): return bis(lambda n: d4p_ok(c, n), 60, 20000)
def hs4l_n0(c, N=60000):
    last = 1
    for n in range(2, N + 1):
        M = -((-c.numerator * n * n) // c.denominator)
        if not M ** 3 >= 8 * n * (2 * n - 1) ** 4: last = n
    return last + 1
def k4_n0(c):
    if 71 * c <= 40: return math.inf
    n = 10
    while not all(71 * math.ceil(c * m * m) >= 20 * (2 * m - 1) * (m + 15) for m in range(n, n + 200)): n += 1
    return n
CERT = {0.55: 500, 0.6: 409, 0.65: 340, 0.7: 287}
def interp(c):
    ks = sorted(CERT); c = min(max(c, ks[0]), ks[-1])
    for a, b in zip(ks, ks[1:]):
        if a <= c <= b: return CERT[a] + (CERT[b] - CERT[a]) * (c - a) / (b - a)
grid = [F(x, 400) for x in range(220, 241)]           # 0.55, 0.5525, ..., 0.6
out = []
for c in grid:
    d3 = d3_n0(c); hs = hs4l_n0(c); k4 = k4_n0(float(c))
    d4 = d4p_n0(c) if k4 > max(hs, d3) else float('nan')      # D4P irrelevant once K4 <= the other rows
    m4 = min(k4, max(d4 if d4 == d4 else 0, hs))
    N = max(interp(float(c)), d3, m4)
    out.append('%.4f:%d' % (float(c), N))
    print('c=%.4f  X6-type %.0f  D3Lv %s  D4P %s  HS4L %s  K4 %s  -> N %d' % (float(c), interp(float(c)), d3, d4, hs, k4, N), flush=True)
print(','.join(out))
