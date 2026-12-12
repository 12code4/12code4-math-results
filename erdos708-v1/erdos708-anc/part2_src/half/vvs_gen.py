# half: Lemma VVs tables for q = 2, 3 (and 4 to a longer grid), using d4low/vvs.py's generator (imported read-only,
# unchanged; only the output directory differs).  Note: notes/half-claude-2026-12-04.md, section 2.
# usage: vvs_gen.py q j_max   -> results/hall_dec3/half/vvs_q<q>.txt  (grid s = q + j/20, j = 1..j_max)
import sys, os
sys.dont_write_bytecode = True
sys.path.insert(0, '/path/to/erdos-708/src/hall_dec3/d4low')
import vvs
OUT = '/path/to/erdos-708/results/hall_dec3/half'
q, jmax = int(sys.argv[1]), int(sys.argv[2])
grid, rows = vvs.table(q, jmax)
fn = os.path.join(OUT, 'vvs_q%d.txt' % q)
with open(fn, 'w') as f:
    f.write('# Lemma VVs table, q=%d: R(V) <= rho(s) for every %d-antichain V with spread t(V) = sum max/v <= s\n' % (q, q))
    f.write('# s  rho(s)  S  L  m*  witness-shape  #shapes(m=2..q) with t <= s-(q-m)\n')
    for s in grid:
        r_, S, L, m_, W, cnts = rows[s]
        f.write('%s %s %d %d %d %s %s\n' % (s, r_, S, L, m_, ','.join(map(str, W)) if W else '-', ','.join(map(str, cnts))))
print('written', fn)
