# band055: Lemma VVs table (S38, notes/d4low-claude-2026-12-04.md s.2) on a finer grid s = q + j/D (S38 used D = 20).
# Same definition of rho_q(s) and same shape generator: imports d4low/vvs.py read-only (shapes, R, spread, sigma, S_of,
# CQ) and only changes the grid.  rho is evaluated per s by prefix maxima over the shapes sorted by spread (identical to
# vvs.table's filter t(W) <= s - (q - m)).  Exact integers / Fractions.
# usage: vvs_fine.py q D jmax out.txt      (grid s = q + j/D, j = 1..jmax; same line format as vvs_q4.txt)
import sys, os, bisect
sys.dont_write_bytecode = True
from fractions import Fraction as F
sys.path.insert(0, '/path/to/erdos-708/src/hall_dec3/d4low')
import vvs
def table(q, D, jmax):
    grid = [q + F(j, D) for j in range(1, jmax + 1)]
    blocks = {}
    for s in grid: blocks.setdefault(vvs.S_of(q, s), []).append(s)
    rows = {}
    for S, ss in sorted(blocks.items()):
        smax = max(ss); sh = vvs.shapes(q, S, smax)
        pre = {}
        for m in range(2, q + 1):
            lst = sorted((vvs.spread(W), vvs.R(W), W) for W in sh[m])
            ts, best, cur = [], [], None
            for t_, r_, W in lst:
                if cur is None or r_ > cur[0]: cur = (r_, W)
                ts.append(t_); best.append(cur)
            pre[m] = (ts, best)
        for s in ss:
            L = max(S, vvs.sigma(s - (q - 1)))
            cands = [(F(2 * (q - 1), L), 1, None)]; cnts = []
            for m in range(2, q + 1):
                ts, best = pre[m]; i = bisect.bisect_right(ts, s - (q - m)); cnts.append(i)
                if i: r_, W = best[i - 1]; cands.append((r_ + F(2 * (q - m), L), m, W))
            val, m_, W = max(cands, key=lambda z: z[0])
            rows[s] = (min(val, vvs.CQ[q]), S, L, m_, W, cnts)
        print('S=%d block s <= %s done' % (S, smax), flush=True)
    return grid, rows
if __name__ == '__main__':
    q, D, jmax, fn = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    grid, rows = table(q, D, jmax)
    with open(fn, 'w') as f:
        f.write('# Lemma VVs table, q=%d, grid s = %d + j/%d: R(V) <= rho(s) for every %d-antichain V with t(V) <= s (vvs_fine.py)\n' % (q, q, D, q))
        f.write('# s  rho(s)  S  L  m*  witness-shape  #shapes(m=2..q) with t <= s-(q-m)\n')
        for s in grid:
            r_, S, L, m_, W, cnts = rows[s]
            f.write('%s %s %d %d %d %s %s\n' % (s, r_, S, L, m_, ','.join(map(str, W)) if W else '-', ','.join(map(str, cnts))))
    print('written', fn)
