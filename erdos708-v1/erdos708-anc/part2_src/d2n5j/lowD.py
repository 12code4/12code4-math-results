# D1 / D2c floors with a lower freezing point N* (S23's proved Case 1' + hybrid Case 2, unchanged), certified with the
# lab's exact interval checker ref18.py (imported read-only).  For each c: the least N* (searched downward) such that
# some grid (T, lam) is certified PASS at n = N* for both D1 and D2c; monotonicity in n >= N* is S22/S23's.
import sys, os
sys.dont_write_bytecode = True
sys.path.insert(0, '/path/to/erdos-708/src/hall_dec3/thm15')
from fractions import Fraction as F
from ref18 import D
TG = [F(i, 100) for i in range(150, 401)]; LAMS = [F(i, 4) for i in range(5)]
def ok(nm, n, c):
    for T in TG:
        for lam in LAMS:
            if D(n, c, nm, T, lam, n) is True: return (T, lam)
    return None
for cs in sys.argv[2:]:
    c = F(cs); start = int(sys.argv[1]); last = None
    for N in range(start, 0, -10):
        r1, r2 = ok('D1', N, c), ok('D2c', N, c)
        if r1 and r2: last = (N, r1, r2)
        else:
            print('c=%s: D1/D2c certified at N* = %s; at N* = %d: D1 %s, D2c %s' % (cs, last, N, r1, r2), flush=True); break
