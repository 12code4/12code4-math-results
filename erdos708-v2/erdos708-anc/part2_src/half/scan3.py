# half, builder 2026-12-04 evening (task 3): which row binds for c in [1/2, 0.55], checker A only, coarse.
# For a row and c, estimate the last failing n in [lo, hi] by a downward scan with step ST (first failure found from
# the top), then every n in that step.  [heuristic]: failures between probe points above the found one are not seen
# (the D4P rows are not monotone in n).  Rows (all imported read-only, unchanged):
#   D4P1  S38's D4P (k <= n+1, Regime III), pieces 1/D, via band055/d4pf.py
#   D4P3  S44's D4P (k <= n+3, (P5)), pieces 1/D, via half/dqpf.py
#   D3Y   S40's D3Y (k <= n+1), lower060/d3y.py checker A
#   D3P3, D2P3  S44's D3P / D2P (k <= n+3, pieces 1/20), half/dqp_A.py
#   X6C   S40's X6C, lower060/x6c.py
# usage: scan3.py ROW c lo hi ST [D table]
import sys, time, os
sys.dont_write_bytecode = True
from fractions import Fraction as F
ROOT = '/path/to/erdos-708/src/hall_dec3'
row, c, lo, hi, st = sys.argv[1], F(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
D = int(sys.argv[6]) if len(sys.argv) > 6 else 200
TAB = sys.argv[7] if len(sys.argv) > 7 else '/path/to/erdos-708/results/hall_dec3/band055/vvs_q4_d200.txt'
if row == 'D4P1':
    sys.path.insert(0, ROOT + '/band055'); import d4pf; d4pf.setup(D, TAB); ok = lambda n: d4pf.PA.check_n(c, n)[0]
elif row == 'D4P3':
    sys.path.insert(0, ROOT + '/half'); import dqpf; dqpf.setup(D, TAB); ok = lambda n: dqpf.PA.check_n(c, n)[0]
elif row in ('D3P3', 'D2P3'):
    os.environ['Q'] = row[1]; sys.path.insert(0, ROOT + '/half'); import dqp_A; dqp_A.setq(int(row[1])); ok = lambda n: dqp_A.check_n(c, n)[0]
elif row == 'D3Y':
    sys.path.insert(0, ROOT + '/lower060'); import d3y
    def ok(n):
        d3y.A.setrow('D3Y')
        return any(d3y.checkA(c, n, n, *TL)[0] for TL in d3y.fl_cands(c, n, maxc=4))
elif row == 'X6C':
    sys.path.insert(0, ROOT + '/lower060'); import x6c; ok = lambda n: x6c.leastT(n, c * n * n) is not None
t0 = time.time(); last = None; n = hi; probes = 0
while n >= lo:
    probes += 1
    if not ok(n):
        last = n
        for m in range(min(hi, n + st - 1), n, -1):
            probes += 1
            if not ok(m): last = m; break
        break
    n -= st
print('%s c=%s n in [%d, %d] step %d: last failing n (coarse) = %s -> holds from %s [heuristic, checker A at %d probes]; %.0f s'
      % (row, c, lo, hi, st, last, (last + 1) if last else lo, probes, time.time() - t0), flush=True)
