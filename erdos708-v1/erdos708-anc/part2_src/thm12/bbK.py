# hall15: exhaustive branch-and-bound proof that F(V) := v4*E(V) >= q for EVERY 4-antichain v1<v2<v3<v4
# (no ratio bound), where E(V) = density of integers divisible by some v_i.
# Facts used (proved in notes.md, Lemma K4):
#  (chain rule)  F = sum_i x_i f_i,  x_i = v4/v_i,  f_i = f(b_ij : j > i),  b_ij = v_j/gcd(v_i,v_j);
#  b_ij = numerator of the reduced fraction v_j/v_i = beta/alpha, alpha >= 2 (antichain), beta >= 3;
#  f_i depends only on the integers b_ij (lcms of them); Harris: f(A u B) >= f(A) f(B), f(b) = 1 - 1/b;
#  for a pair with beta > B: 1 - 1/b >= cB := 1 - 1/(B+1), and x_i (1 - 1/b) >= x_j (alpha <= beta - 1).
# Search: pairs processed in a fixed order; a pair whose endpoints are not yet linked by known ratios is branched
# into every reduced fraction beta/alpha with 2 <= alpha < beta <= B, or '*' (beta > B); a pair whose endpoints
# are linked has its ratio forced (must be > 1, alpha >= 2, and beta > B if the pair was '*').
# Bound at a node: unassigned pairs are treated like '*' with cB replaced by 2/3 (beta >= 3).  Free component
# scalars are set to the least solution of x_i >= x_j (i<j) (the bound is nondecreasing in every x), which is a
# lower bound over all configurations of the node.  Arithmetic: exact Fractions throughout.
# bbK.py: the same search for K-antichains (K vertices, vertex K-1 = max).
# usage: bbK.py K q B
import sys, math, itertools
from fractions import Fraction as Fr
c3 = Fr(2, 3)
def setB(b):
    global B, cB, FRACS
    B = b; cB = 1 - Fr(1, B + 1)
    FRACS = [Fr(bb, a) for bb in range(3, B + 1) for a in range(2, bb) if math.gcd(a, bb) == 1]
K = 4
PAIRS = []
def setK(k):
    global K, PAIRS
    K = k; PAIRS = [(i, j) for i in range(K - 2, -1, -1) for j in range(K - 1, i, -1)]
setK(4)
def lcm(a, b): return a * b // math.gcd(a, b)
FC = {}
def favoid(ms):
    ms = tuple(sorted(ms))
    if ms in FC: return FC[ms]
    tot = Fr(0)
    for r in range(len(ms) + 1):
        for S in itertools.combinations(ms, r):
            l = 1
            for x in S: l = lcm(l, x)
            tot += Fr((-1) ** r, l)
    FC[ms] = tot; return tot
def components(rat):
    # rat: dict pair->Fraction r = v_j/v_i (known).  Returns xi: vertex -> (root, value relative to root) or None if
    # inconsistent.  value = v_vertex / v_root.
    rel = {k: (k, Fr(1)) for k in range(K)}
    def find(k):
        r, val = rel[k]
        if r == k: return k, Fr(1)
        rr, vv = find(r); rel[k] = (rr, val * vv); return rel[k]
    for (i, j), r in rat.items():
        ri, vi = find(i); rj, vj = find(j)
        if ri == rj:
            if vj / vi != r: return None
        else:
            rel[rj] = (ri, vi * r / vj)     # v_rj = v_j / vj = v_i * r / vj = v_ri * vi * r / vj
    return {k: find(k) for k in range(K)}
def bound(rat, star, unassigned):
    comp = components(rat)
    if comp is None: return None
    # v_k = s_root * w_k ; x_k = v4/v_k.  root of 3's component: fixed with v4 = 1.
    roots = set(r for r, _ in comp.values())
    r4, w4 = comp[K - 1]
    # parametrize by u_root = 1/v_root (x_k = u_root / w_k * v4); set v4 = 1 -> u_r4 = w4
    u = {r: None for r in roots}; u[r4] = w4
    def xk(k):
        r, w = comp[k]; return None if u[r] is None else u[r] / w
    # least solution of x_i >= x_j for i < j, x >= 1: increasing iteration (start from lower bound 0 -> use 1)
    for r in roots:
        if u[r] is None: u[r] = Fr(0)
    for it in range(4 * K):
        changed = False
        for i in range(K):
            for j in range(i + 1, K):
                ri, wi = comp[i]
                if ri == r4: continue
                need = xk(j) * wi            # x_i = u/wi >= x_j
                if u[ri] < need: u[ri] = need; changed = True
        if not changed: break
    else:
        return None
    x = [xk(k) for k in range(K)]
    if x[K - 1] != 1: return None
    for i in range(K):
        for j in range(i + 1, K):
            if x[i] < x[j]: return None
    tot = Fr(0)
    for i in range(K):
        known = []; sfac = []    # star-like pairs: (c, j)
        for j in range(i + 1, K):
            p = (i, j)
            ci, wi = comp[i]; cj, wj = comp[j]
            if ci == cj:
                r = wj / wi                      # v_j / v_i
                if r <= 1 or r.denominator < 2: return None      # order / antichain violated
                if p in star and r.numerator <= B: return None    # '*' means beta > B
                known.append(r.numerator)
            elif p in unassigned: sfac.append((c3, j))
            else: sfac.append((cB, j))           # star pair, endpoints unlinked
        t = favoid(known)
        if sfac:
            sfac.sort(key=lambda z: z[1])
            cj, jstar = sfac[0]
            for cc, _ in sfac[1:]: t *= cc
            t *= max(cj * x[i], x[jstar])
        else:
            t *= x[i]
        tot += t
    return tot
if __name__ == '__main__':
    setK(int(sys.argv[1])); q = Fr(sys.argv[2]); setB(int(sys.argv[3]))
    stats = {'nodes': 0, 'pruned': 0, 'leaves': 0, 'infeasible': 0}
    bad = []; minleaf = [None]
    def dfs(idx, rat, star):
        stats['nodes'] += 1
        unassigned = set(PAIRS[idx:])
        lb = bound(rat, star, unassigned)
        if lb is None: stats['infeasible'] += 1; return
        if lb >= q:
            stats['pruned'] += 1
            if idx == len(PAIRS):
                stats['leaves'] += 1
                if minleaf[0] is None or lb < minleaf[0][0]: minleaf[0] = (lb, dict(rat), set(star))
            return
        if idx == len(PAIRS):
            stats['leaves'] += 1; bad.append((lb, dict(rat), set(star)))
            return
        p = PAIRS[idx]
        comp = components(rat)
        if comp[p[0]][0] == comp[p[1]][0]:          # forced
            dfs(idx + 1, rat, star); return
        for fr in FRACS:
            rat2 = dict(rat); rat2[p] = fr; dfs(idx + 1, rat2, star)
        dfs(idx + 1, rat, star | {p})
    dfs(0, {}, frozenset())
    print('q', q, 'B', B, 'stats', stats, 'unresolved leaves', len(bad), flush=True)
    bad.sort(key=lambda z: z[0])
    for lb, rat, star in bad[:10]: print('  LB', float(lb), lb, {k: str(v) for k, v in rat.items()}, sorted(star))
    if minleaf[0]: print('least resolved full leaf', float(minleaf[0][0]), minleaf[0][0], {k: str(v) for k, v in minleaf[0][1].items()}, sorted(minleaf[0][2]))
