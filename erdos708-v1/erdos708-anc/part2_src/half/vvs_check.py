# half: copy of d4low/vvs_check.py with OUT = results/hall_dec3/half (only change).
# (1) Re-enumerates the connected S-tight shapes by SPANNING TREES instead of leaf extension: every connected graph on
#     m <= 4 vertices has a spanning tree that is a path (rooted at an end) or, for m = 4, a star (rooted at its centre);
#     each tree edge is a tight ratio y/x (x + y < S, gcd 1, x, y >= 2, either orientation) with max(x,y)/min(x,y) <= r(s).
#     Shapes = primitive integer normalisations that are antichains with spread <= s - (q - m) (tightness of non-tree
#     pairs is irrelevant: a set with a tight spanning tree is connected).  Compares the shape SETS with vvs.py's
#     generator (imported only for the comparison), and recomputes rho(s) from the definition; compares with the file.
# (2) Brute force: every primitive q-antichain with max <= N satisfies R(V) <= rho(s) for the least grid s >= t(V).
# usage: vvs_check.py q N_brute
import sys, os, itertools
from math import gcd
from fractions import Fraction as Fr
OUT = '/path/to/erdos-708/results/hall_dec3/half'
def lcm2(a, b): return a * b // gcd(a, b)
def Rval(V):
    L = 1
    for v in V: L = lcm2(L, v)
    num = sum(2 * (L // lcm2(V[i], V[j])) for i in range(len(V)) for j in range(i + 1, len(V)))
    return Fr(num, sum(L // v for v in V))
def tval(V): return sum(Fr(max(V), v) for v in V)
def is_anti(V): return len(set(V)) == len(V) and not any(a != b and b % a == 0 for a in V for b in V)
def norm(xs):          # xs: Fractions -> primitive sorted integer tuple
    den = 1
    for x in xs: den = den * x.denominator // gcd(den, x.denominator)
    ints = [int(x * den) for x in xs]
    g = 0
    for z in ints: g = gcd(g, z)
    return tuple(sorted(z // g for z in ints))
def edge_ratios(S, rmax):
    out = []
    for x in range(2, S):
        for y in range(2, S):
            if x != y and x + y < S and gcd(x, y) == 1 and Fr(max(x, y), min(x, y)) <= rmax: out.append(Fr(y, x))
    return out
def tree_shapes(m, S, rmax, lim):
    ers = edge_ratios(S, rmax); res = set()
    def ok_partial(xs): return max(xs) / min(xs) <= rmax
    if m == 2:
        for r in ers:
            V = norm([Fr(1), r])
            if is_anti(V) and tval(V) <= lim: res.add(V)
        return res
    # paths rooted at an end
    def path(xs):
        if len(xs) == m:
            V = norm(xs)
            if is_anti(V) and tval(V) <= lim: res.add(V)
            return
        for r in ers:
            nx = xs + [xs[-1] * r]
            if ok_partial(nx): path(nx)
    path([Fr(1)])
    if m == 4:
        for r1, r2, r3 in itertools.product(ers, repeat=3):
            xs = [Fr(1), r1, r2, r3]
            if ok_partial(xs):
                V = norm(xs)
                if is_anti(V) and tval(V) <= lim: res.add(V)
    return res
if __name__ == '__main__':
    q, N = int(sys.argv[1]), int(sys.argv[2])
    sys.dont_write_bytecode = True
    sys.path.insert(0, '/path/to/erdos-708/src/hall_dec3/d4low'); sys.dont_write_bytecode = True
    import vvs                                     # only for S_of and the generator's shape sets (comparison)
    rows = []
    for line in open(os.path.join(OUT, 'vvs_q%d.txt' % q)):
        if line.startswith('#'): continue
        p = line.split(); rows.append((Fr(p[0]), Fr(p[1]), int(p[2]), int(p[3])))
    cq = {2: Fr(2, 5), 3: Fr(20, 31), 4: Fr(6, 7)}[q]
    bad = 0; blocks = {}
    for s, rho, S, L in rows: blocks.setdefault(S, []).append((s, rho, L))
    for S, lst in sorted(blocks.items()):
        smax = max(s for s, _, _ in lst); rmax = smax - (q - 1)
        T = {m: tree_shapes(m, S, rmax, smax - (q - m)) for m in range(2, q + 1)}
        G = vvs.shapes(q, S, smax)
        for m in range(2, q + 1):
            if T[m] != set(G[m]):
                bad += 1; print('SHAPE SET MISMATCH q=%d S=%d m=%d: tree %d vs generator %d' % (q, S, m, len(T[m]), len(G[m])))
        print('q=%d S=%d s<=%s: tree enumeration sizes %s, identical to generator: %s' % (q, S, smax, {m: len(T[m]) for m in T},
              all(T[m] == set(G[m]) for m in T)), flush=True)
        for s, rho, L in lst:
            a = 2
            while Fr(a + 1, a) > s - (q - 1): a += 1
            Lc = max(S, 2 * a + 1)
            best = Fr(2 * (q - 1), Lc)
            for m in range(2, q + 1):
                vals = [Rval(V) for V in T[m] if tval(V) <= s - (q - m)]
                if vals: best = max(best, max(vals) + Fr(2 * (q - m), Lc))
            best = min(best, cq)
            if best != rho or Lc != L: bad += 1; print('VALUE MISMATCH s=%s file %s/%d recomputed %s/%d' % (s, rho, L, best, Lc))
    print('table recomputed from tree enumeration: %d rows, mismatches %d' % (len(rows), bad), flush=True)
    # brute force
    grid = [s for s, _, _, _ in rows]; rhos = {s: r for s, r, _, _ in rows}
    cnt = 0; worst = Fr(0); bf = 0
    for V in itertools.combinations(range(1, N + 1), q):
        if not is_anti(V): continue
        g = 0
        for v in V: g = gcd(g, v)
        if g != 1: continue
        t = tval(V)
        if t > grid[-1]: continue
        s = next(x for x in grid if x >= t); r = Rval(V); cnt += 1
        if r > rhos[s]: bf += 1; print('BRUTE FAIL', V, t, r, rhos[s])
        if rhos[s] > 0: worst = max(worst, r / rhos[s])
    print('brute force: primitive %d-antichains with max <= %d and t <= %s: %d sets, failures %d, max R/rho = %.4f'
          % (q, N, grid[-1], cnt, bf, float(worst)))
    print('ALL CHECKS PASS' if bad == 0 and bf == 0 else 'CHECK FAILED')
