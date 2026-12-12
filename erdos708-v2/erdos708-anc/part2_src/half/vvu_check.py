# half, VVu builder 2026-12-05: independent check of the Lemma VVu table (notes/vvu-claude-2026-12-05.md, section 3).
# Shares no code with vvu_gen.py (only the table files are read).  Three checks, exact integers / Fractions:
#  (1) SHAPES: for each tight threshold S used by the table, the connected S-tight shapes of sizes 2, 3, 4 are rebuilt by a
#      different construction (all spanning trees on <= 4 labelled vertices -- paths and stars -- with a tight reduced
#      ratio on every edge, values as Fractions, then normalised) and filtered by t(W) <= smax - (4 - m); their u-values
#      are computed by a different formula (recursive disjoint decomposition
#         U(v_1..v_k) = U(v_1..v_{k-1}) + (1/v_k)(1 - U({lcm(v_i, v_k)/v_k : i < k}))   ),
#      and the table's u_comp(s) is recomputed from the definition at every grid point (0 mismatches required).
#  (2) FLOOR: 1 - rho4(s)/2 re-read from the VVs table, u4 = max(u_comp, floor) re-derived.
#  (3) BRUTE: every primitive 4-antichain V with max(V) <= NMAX and t(V) <= SMAX: U(V)/D(V) >= u4(s*) with s* the least
#      grid point >= t(V) (recursive U; integer test).  Reports violations (must be 0) and min (U/D)/u4.
# usage: vvu_check.py table rho_table NMAX [shapes|brute|all]
import sys, time
from math import gcd
from fractions import Fraction as F

def lcm(a, b): return a // gcd(a, b) * b
def U_rec(V):
    """density of the multiples of the positive integers V (recursive disjoint decomposition)."""
    if not V: return F(0)
    if 1 in V: return F(1)
    V = list(V); tot = F(0)
    for k in range(len(V)):
        vk = V[k]
        sub = sorted(set(lcm(V[i], vk) // vk for i in range(k)))
        tot += F(1, vk) * (1 - U_rec(sub))
    return tot

def read_table(fn):
    rows = {}
    for line in open(fn):
        if line.startswith('#'): continue
        p = line.split()
        rows[F(p[0])] = dict(u4=F(p[1]), uc=F(p[2]), ub=F(p[3]), S=int(p[4]), L=int(p[5]), cnt=[int(x) for x in p[8].split(',')])
    return rows

def sig(r):
    a = 2
    while F(a + 1, a) > r: a += 1
    return 2 * a + 1

def tree_shapes(S, smax):
    """connected S-tight shapes of size m = 2, 3, 4 with t <= smax - (4 - m), via spanning trees: every tree on <= 4
    vertices is a path or a star.  Paths are built as integer SEQUENCES extended at the last vertex, stars as a centre
    with an unordered multiset of leaf ratios.  A prefix (a connected subtree of size k, obtained by deleting leaves) of a
    valid size-m shape is an antichain with t <= smax - (4 - k) (note s.2, step (iii)), so prefixes are pruned by that."""
    rmax = smax - 3
    R = []
    for a in range(2, S):
        for b in range(a + 1, S - a):
            if gcd(a, b) == 1 and F(b, a) <= rmax: R += [(a, b), (b, a)]       # (x, y): new / old = y / x
    def good(V, k):
        if len(set(V)) < k: return False
        for i in range(k):
            for j in range(k):
                if i != j and V[j] % V[i] == 0: return False
        mx = max(V)
        if sum(mx / v for v in V) > float(smax - (4 - k)) + 1e-9: return False
        return sum(F(mx, v) for v in V) <= smax - (4 - k)
    def red(V):
        g = 0
        for z in V: g = gcd(g, z)
        return tuple(z // g for z in V)
    out = {2: set(), 3: set(), 4: set()}
    # paths
    lev = set()
    for x, y in R:
        V = (x, y)
        if good(V, 2): lev.add(V); out[2].add(tuple(sorted(V)))
    for k in (3, 4):
        nxt = set()
        for V in lev:
            for x, y in R:
                W = red(tuple(z * x for z in V) + (V[-1] * y,))
                if good(W, k): nxt.add(W)
        for W in nxt: out[k].add(tuple(sorted(W)))
        lev = nxt
    # stars (centre first): leaves as ratios to the centre, nondecreasing index order (a multiset)
    for i1 in range(len(R)):
        x1, y1 = R[i1]
        for i2 in range(i1, len(R)):
            x2, y2 = R[i2]
            V3 = red((x1 * x2, y1 * x2, x1 * y2))
            if not good(V3, 3): continue
            out[3].add(tuple(sorted(V3)))
            for i3 in range(i2, len(R)):
                x3, y3 = R[i3]
                V4 = red((x1 * x2 * x3, y1 * x2 * x3, x1 * y2 * x3, x1 * x2 * y3))
                if good(V4, 4): out[4].add(tuple(sorted(V4)))
    return out

def u_comp_def(s, S, L, mins):
    """Recompute u_comp(s) from the note's definition; mins[m] = min{u(W) : W in Sh_m, t(W) <= s - (4 - m)} or None."""
    beta = {1: 1 - F(3, L)}
    for m in (2, 3, 4):
        if mins[m] is not None: beta[m] = mins[m] - (F(4 - m, L) if m < 4 else 0)
    cands = []
    if 4 in beta: cands.append(beta[4])
    for P in [(3, 1), (2, 2), (2, 1, 1), (1, 1, 1, 1)]:
        if all(m in beta for m in P):
            bs = [beta[m] for m in P]
            cands.append(sum(F(m) / s * b for m, b in zip(P, bs)) + (1 - F(4) / s) * min(bs))
    return min(cands)

def check_shapes(tab, rho):
    t0 = time.time(); bad = 0
    byS = {}
    for s, r in tab.items(): byS.setdefault(r['S'], []).append(s)
    for S, ss in sorted(byS.items()):
        smax = max(ss); sh = tree_shapes(S, smax)
        lists = {m: [(sum(F(max(W), w) for w in W), U_rec(W) / sum(F(1, w) for w in W)) for W in sh[m]] for m in (2, 3, 4)}
        print('  S=%d smax=%s: tree-built shapes |Sh_2..4| = %s (%.0f s)' % (S, smax, [len(sh[m]) for m in (2, 3, 4)], time.time() - t0), flush=True)
        # sweep s upward, consuming each list (sorted by t) with a pointer and keeping a running minimum
        srt = {m: sorted(lists[m]) for m in (2, 3, 4)}; ptr = {m: 0 for m in (2, 3, 4)}; cur = {m: None for m in (2, 3, 4)}
        for s in sorted(ss):
            r = tab[s]
            for m in (2, 3, 4):
                lst = srt[m]
                while ptr[m] < len(lst) and lst[ptr[m]][0] <= s - (4 - m):
                    u = lst[ptr[m]][1]
                    if cur[m] is None or u < cur[m]: cur[m] = u
                    ptr[m] += 1
            L = max(S, sig(s - 3))
            uc = u_comp_def(s, S, L, cur); ub = 1 - rho[s] / 2
            cnt = [ptr[m] for m in (2, 3, 4)]
            if cnt != r['cnt']:
                bad += 1
                if bad < 10: print('  COUNT MISMATCH s=%s: table %s, trees %s' % (s, r['cnt'], cnt))
            if L != r['L'] or uc != r['uc'] or ub != r['ub'] or max(uc, ub) != r['u4']:
                bad += 1
                if bad < 10: print('  MISMATCH s=%s: table %s / %s / %s, recomputed L=%d %s / %s' % (s, r['uc'], r['ub'], r['u4'], L, uc, ub))
    print('SHAPES+DEF: %d grid points recomputed, %d mismatches (%.0f s)' % (len(tab), bad, time.time() - t0), flush=True)
    return bad

def check_brute(tab, NMAX):
    t0 = time.time(); grid = sorted(tab); D = 200; smax = grid[-1]; g0 = grid[0]
    assert all(s == 4 + F(j + 1, D) for j, s in enumerate(grid))
    n = 0; bad = 0; worst = {}
    smf = float(smax) + 1e-9
    for d in range(5, NMAX + 1):
        for c in range(2, d):
            if d % c == 0: continue
            if d / c + 2 > smf: continue
            for b in range(2, c):
                if c % b == 0 or d % b == 0: continue
                if d / b + d / c + 1 > smf: continue
                for a in range(2, b):
                    if b % a == 0 or c % a == 0 or d % a == 0: continue
                    if d / a + d / b + d / c + 1 > smf: continue
                    if gcd(gcd(a, b), gcd(c, d)) != 1: continue
                    V = (a, b, c, d); t = F(d, a) + F(d, b) + F(d, c) + 1
                    if t > smax: continue
                    x = (t - 4) * D; j = -((-x.numerator) // x.denominator)   # ceil(D (t - 4))
                    j = max(j, 1); s = 4 + F(j, D)
                    u = U_rec(V) / (F(1, a) + F(1, b) + F(1, c) + F(1, d)); n += 1
                    q = u / tab[s]['u4']
                    if q < 1:
                        bad += 1
                        if bad < 10: print('  VIOLATION V=%s t=%s u=%s u4(%s)=%s' % (V, t, u, s, tab[s]['u4']))
                    if s not in worst or q < worst[s][0]: worst[s] = (q, V)
        if d % 20 == 0: print('  ... max=%d sets=%d violations=%d %.0f s' % (d, n, bad, time.time() - t0), flush=True)
    mq = min(w[0] for w in worst.values())
    tight = sum(1 for w in worst.values() if w[0] == 1)
    print('BRUTE: %d primitive 4-antichains with max <= %d and t <= %s: %d violations; min (U/D)/u4 = %.6f; '
          'grid points attained with equality: %d of %d hit (%.0f s)' % (n, NMAX, smax, bad, float(mq), tight, len(worst), time.time() - t0), flush=True)
    return bad, worst

if __name__ == '__main__':
    tab = read_table(sys.argv[1]); rho = {}
    for line in open(sys.argv[2]):
        if not line.startswith('#'): a, b = line.split()[:2]; rho[F(a)] = F(b)
    NMAX = int(sys.argv[3]); what = sys.argv[4] if len(sys.argv) > 4 else 'all'
    if what in ('shapes', 'all'): check_shapes(tab, rho)
    if what in ('brute', 'all'):
        bad, worst = check_brute(tab, NMAX)
        for s in sorted(worst)[::25]: print('  s=%-8s min (U/D)/u4 = %.5f at %s' % (s, float(worst[s][0]), worst[s][1]))
