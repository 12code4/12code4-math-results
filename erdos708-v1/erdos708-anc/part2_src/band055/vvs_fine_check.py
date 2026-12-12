# band055: independent check of a fine-grid Lemma VVs table (vvs_fine.py output), as S38's d4low/vvs_check.py does for
# the 1/20 table, and using its shape enumeration (imported read-only): (1) the shapes are re-enumerated by spanning
# trees (vvs_check.tree_shapes) per S block and compared set-wise with the generator's (vvs.shapes); (2) rho(s) is
# recomputed from the definition at every grid row from the tree enumeration (direct filter t(W) <= s - (q - m), no
# prefix maxima) and compared with the file; (3) brute force: every primitive 4-antichain with max <= N and t(V) <= the
# last grid s satisfies R(V) <= rho(least grid s >= t(V)).
# usage: vvs_fine_check.py table.txt N
import sys, os, itertools, bisect
sys.dont_write_bytecode = True
from math import gcd
from fractions import Fraction as Fr
sys.path.insert(0, '/path/to/erdos-708/src/hall_dec3/d4low')
import vvs, vvs_check as VC
fn, N = sys.argv[1], int(sys.argv[2]); q = 4; cq = Fr(6, 7)
rows = []
for line in open(fn):
    if line.startswith('#'): continue
    p = line.split(); rows.append((Fr(p[0]), Fr(p[1]), int(p[2]), int(p[3])))
bad = 0; blocks = {}
for s, rho, S, L in rows: blocks.setdefault(S, []).append((s, rho, L))
for S, lst in sorted(blocks.items()):
    smax = max(s for s, _, _ in lst); rmax = smax - (q - 1)
    T = {m: VC.tree_shapes(m, S, rmax, smax - (q - m)) for m in range(2, q + 1)}
    G = vvs.shapes(q, S, smax)
    same = all(T[m] == set(G[m]) for m in T)
    if not same: bad += 1
    print('S=%d s<=%s: tree enumeration sizes %s, identical to generator: %s' % (S, smax, {m: len(T[m]) for m in T}, same), flush=True)
    vals = {m: [(VC.tval(V), VC.Rval(V)) for V in T[m]] for m in T}
    for s, rho, L in lst:
        a = 2
        while Fr(a + 1, a) > s - (q - 1): a += 1
        Lc = max(S, 2 * a + 1); best = Fr(2 * (q - 1), Lc)
        for m in range(2, q + 1):
            v = [r for t, r in vals[m] if t <= s - (q - m)]
            if v: best = max(best, max(v) + Fr(2 * (q - m), Lc))
        best = min(best, cq)
        if best != rho or Lc != L: bad += 1; print('VALUE MISMATCH s=%s file %s/%d recomputed %s/%d' % (s, rho, L, best, Lc))
print('table %s recomputed from tree enumeration: %d rows, mismatches %d' % (os.path.basename(fn), len(rows), bad), flush=True)
grid = [s for s, _, _, _ in rows]; rhos = {s: r for s, r, _, _ in rows}
cnt = 0; worst = Fr(0); bf = 0
for V in itertools.combinations(range(1, N + 1), q):
    if not VC.is_anti(V): continue
    g = 0
    for v in V: g = gcd(g, v)
    if g != 1: continue
    t = VC.tval(V)
    if t > grid[-1]: continue
    s = grid[bisect.bisect_left(grid, t)]; r = VC.Rval(V); cnt += 1
    if r > rhos[s]: bf += 1; print('BRUTE FAIL', V, t, r, rhos[s])
    if rhos[s] > 0: worst = max(worst, r / rhos[s])
print('brute force: primitive 4-antichains with max <= %d and t <= %s: %d sets, failures %d, max R/rho = %.4f'
      % (N, grid[-1], cnt, bf, float(worst)))
print('ALL CHECKS PASS' if bad == 0 and bf == 0 else 'CHECK FAILED')
