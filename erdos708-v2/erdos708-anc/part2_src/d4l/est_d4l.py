# d4l task 3 [heuristic]: band-threshold function N(c') for 0.55 <= c' <= 0.7 on a fine grid, to feed below23/est_open.py
# (S32's open-list model: (n, M) open iff GS-feasible and n < N(M/n^2), N interpolated linearly in c').
# N(c') = max over the violator types of the least n from which that type is closed:
#   - X6, XV7, D1L, D2cL, D2nL, LOC, HSL/Ch, K5: certified values at c = 0.55 / 0.6 / 0.65 (task 2) and 0.7 (S30/S33),
#     interpolated linearly in c' (all well below the binding row, so the interpolation hardly matters);
#   - D3Lv (q = 3, c_3 = 20/31): float n0 at each c' (checker A's float prefilter fl_cands, least n with a candidate
#     grid point, assuming the row is upward closed in n -- true on every certified sweep);
#   - m' = 4: min(D4L float n0, K4 closed form n0) at each c'  (K4: 71M >= 20(2n-1)(n+15) at M = c' n^2).
# Floats only: every number here is an estimate.  usage: est_d4l.py  -> prints "c:N,c:N,..." on the last line
import sys, math
sys.dont_write_bytecode = True
sys.argv = [sys.argv[0], 'D4L']
sys.path.insert(0, '/path/to/erdos-708/src/hall_dec3/d4l')
from fractions import Fraction as F
import d4l
A = d4l.A
A.ROWS['D3Lv'] = dict(q=3, dl=F(4, 15), u=8, e=7, kex=1, cV=F(20, 21), kap=5, vvt=F(20, 31), ycap=F(31, 21), kc=(F(8, 3), 6), cmin=F(16, 31))
def fl_n0(row, c, lo=60, hi=200000):
    A.setrow(row); ok = lambda n: bool(A.fl_cands(c, n, maxc=1))
    if not ok(hi): return math.inf
    a, b = lo, hi
    if ok(a): return a
    while b - a > 1:
        m = (a + b) // 2
        if ok(m): b = m
        else: a = m
    return b
def k4_n0(c):
    if 71 * c <= 40: return math.inf
    n = 10
    while not all(71 * math.ceil(c * m * m) >= 20 * (2 * m - 1) * (m + 15) for m in range(n, n + 200)): n += 1
    return n
CERT = {0.55: 500, 0.6: 409, 0.65: 340, 0.7: 287}      # X6 (largest of the certified non-D3/D4 rows at each c)
def interp(c):
    ks = sorted(CERT); c = min(max(c, ks[0]), ks[-1])
    for a, b in zip(ks, ks[1:]):
        if a <= c <= b: return CERT[a] + (CERT[b] - CERT[a]) * (c - a) / (b - a)
grid = [F(x, 400) for x in range(220, 281)]           # 0.55, 0.5525, ..., 0.7
out = []
for c in grid:
    d3 = fl_n0('D3Lv', c); d4 = fl_n0('D4L', c) if c < F(16, 25) else math.inf; k4 = k4_n0(float(c))
    N = max(interp(float(c)), d3, min(d4, k4))
    out.append('%.4f:%d' % (float(c), N))
    print('c=%.4f  X6-type %.0f  D3Lv %s  D4L %s  K4 %s  -> N %d' % (float(c), interp(float(c)), d3, d4, k4, N), flush=True)
print(','.join(out))
