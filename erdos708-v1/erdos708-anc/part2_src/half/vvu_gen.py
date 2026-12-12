# half, VVu builder 2026-12-05: Lemma VVu (q = 4), generator.  Note: notes/vvu-claude-2026-12-05.md, section 2.
#
# For a 4-antichain V put D(V) = sum 1/v, U(V) = sum_{S nonempty} (-1)^{|S|+1} / lcm(S) (density of the multiples of V),
# u(V) = U(V)/D(V), t(V) = sum max(V)/v (spread).  Claim: u(V) >= u4(s) whenever t(V) <= s, where
#   u4(s) = max( 1 - rho4(s)/2 ,  min( min{u(W) : W in Sh_4(S; s)} ,  min over partitions P of 4 with >= 2 parts of
#                                      sum_i (m_i/s) beta_{m_i} + (1 - 4/s) min_i beta_{m_i} ) )
#   beta_1 = 1 - 3/L,  beta_m = min{u(W) : W in Sh_m(S; s)} - (4 - m)/L  (m = 2, 3; a part whose list is empty
#   makes the partition impossible),  L = max(S, sigma(s - 3)),
#   Sh_m(S; s) = connected S-tight shapes of size m with t(W) <= s - (4 - m) (leaf extension, pruned per level, exactly
#   as Lemma VVs / d4low/vvs.py), rho4 = the verified Lemma VVs table on the same grid.
# Exact integers and Fractions throughout; the shape generator is re-implemented here (integer arithmetic) and does not
# import d4low/vvs.py.  Grid s = 4 + j/D, j = 1..JMAX.
# usage: vvu_gen.py D JMAX rho_table out.txt
import sys, time, bisect
from math import gcd
from fractions import Fraction as F
from functools import reduce
from itertools import combinations

def lcm(a, b): return a // gcd(a, b) * b
def spread(V): m = max(V); return sum(F(m, v) for v in V)
def Dsum(V): return sum(F(1, v) for v in V)
def Uden(V):
    U = F(0)
    for r in range(1, len(V) + 1):
        for S in combinations(V, r):
            U += F((-1) ** (r + 1), reduce(lcm, S))
    return U
def u_of(V): return Uden(V) / Dsum(V)
def sigma(r):
    a = 2
    while F(a + 1, a) > r: a += 1
    return 2 * a + 1
def S_of(s):                       # tight threshold schedule (any S >= 5 is valid; larger = sharper, slower)
    return 40 if s <= F(23, 5) else 30
def is_antichain(V):
    return all(V[j] % V[i] for i in range(len(V)) for j in range(i + 1, len(V)))   # V sorted, distinct
def shapes(S, smax, q=4):
    """connected S-tight shapes of sizes 1..q, ratios <= smax - (q-1), pruned at level m by t <= smax - (q - m)."""
    rmax = smax - (q - 1)
    rat = [(a, b) for a in range(2, S) for b in range(a + 1, S) if a + b < S and gcd(a, b) == 1 and F(b, a) <= rmax]
    sh = {1: {(1,)}}
    for m in range(2, q + 1):
        lim = smax - (q - m); limf = float(lim) + 1e-9; new = set()
        for W in sh[m - 1]:
            for w in W:
                for a, b in rat:
                    for x, y in ((a, b), (b, a)):
                        V = [z * x for z in W]; V.append(w * y)
                        g = reduce(gcd, V); V = tuple(sorted(z // g for z in V))
                        if len(set(V)) < m: continue
                        mx = V[-1]
                        if sum(mx / v for v in V) > limf: continue
                        if not is_antichain(V): continue
                        if spread(V) <= lim: new.add(V)
        sh[m] = new
    return sh

def prefix_min(lst):
    """lst of (t, u, W): sort by t, running minimum of u."""
    lst.sort(); ts, best, cur = [], [], None
    for t_, u_, W in lst:
        if cur is None or u_ < cur[0]: cur = (u_, W)
        ts.append(t_); best.append(cur)
    return ts, best

PARTS = [(3, 1), (2, 2), (2, 1, 1), (1, 1, 1, 1)]
def table(D, jmax, rho):
    grid = [4 + F(j, D) for j in range(1, jmax + 1)]
    blocks = {}
    for s in grid: blocks.setdefault(S_of(s), []).append(s)
    rows = {}
    for S, ss in sorted(blocks.items()):
        t0 = time.time(); smax = max(ss); sh = shapes(S, smax)
        pre = {m: prefix_min([(spread(W), u_of(W), W) for W in sh[m]]) for m in (2, 3, 4)}
        print('S=%d block s <= %s: |Sh_2..4| = %s (%.0f s)' % (S, smax, [len(sh[m]) for m in (2, 3, 4)], time.time() - t0),
              flush=True)
        for s in ss:
            L = max(S, sigma(s - 3))
            beta = {1: (1 - F(3, L), None)}; cnt = []
            for m in (2, 3, 4):
                ts, best = pre[m]; i = bisect.bisect_right(ts, s - (4 - m)); cnt.append(i)
                if i:
                    u_, W = best[i - 1]
                    beta[m] = (u_ - F(4 - m, L), W) if m < 4 else (u_, W)
            cands = []
            if 4 in beta: cands.append((beta[4][0], 'conn', beta[4][1]))
            for P in PARTS:
                if any(m not in beta for m in P): continue
                bs = [beta[m][0] for m in P]
                val = sum(F(m) / s * b for m, b in zip(P, bs)) + (1 - F(4) / s) * min(bs)
                W = beta[min(P, key=lambda m: beta[m][0])][1]
                cands.append((val, 'P' + ''.join(map(str, P)), W))
            ucomp, how, W = min(cands, key=lambda z: z[0])
            ubf = 1 - rho[s] / 2
            rows[s] = (max(ucomp, ubf), ucomp, ubf, S, L, how, W, cnt)
    return grid, rows

if __name__ == '__main__':
    D, jmax, tab, fn = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3], sys.argv[4]
    rho = {}
    for line in open(tab):
        if not line.startswith('#'):
            a, b = line.split()[:2]; rho[F(a)] = F(b)
    grid, rows = table(D, jmax, rho)
    with open(fn, 'w') as f:
        f.write('# Lemma VVu table, q=4, grid s = 4 + j/%d: U(V)/D(V) >= u4(s) for every 4-antichain V with t(V) <= s (vvu_gen.py)\n' % D)
        f.write('# rho4 from %s\n' % tab)
        f.write('# s  u4(s)  u_comp  1-rho4/2  S  L  binding(conn|Pparts)  witness  #shapes(m=2..4) with t <= s-(4-m)\n')
        for s in grid:
            u4, uc, ub, S, L, how, W, cnt = rows[s]
            f.write('%s %s %s %s %d %d %s %s %s\n' % (s, u4, uc, ub, S, L, how, ','.join(map(str, W)) if W else '-',
                                                     ','.join(map(str, cnt))))
    print('written', fn)
