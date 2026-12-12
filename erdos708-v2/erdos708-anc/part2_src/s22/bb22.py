# Independent implementation of the search of Lemma r22:BB (rowsS22.tex), written from the lemma's text,
# not from bbK.py.  Exact rationals.  usage: bb22.py K q B   (e.g. 5 109/25 18)
import sys, math, itertools
from fractions import Fraction as F
sys.setrecursionlimit(10000)
K = int(sys.argv[1]); Q = F(sys.argv[2]); B = int(sys.argv[3])
CB = 1 - F(1, B + 1); C3 = F(2, 3)
PAIRS = [(i, j) for i in range(K - 2, -1, -1) for j in range(K - 1, i, -1)]
POS = {p: t for t, p in enumerate(PAIRS)}
FR = [F(b, a) for b in range(3, B + 1) for a in range(2, b) if math.gcd(a, b) == 1]
_fc = {}
def favoid(mods):
    key = tuple(sorted(mods))
    if key not in _fc:
        s = F(0)
        for r in range(len(key) + 1):
            for S in itertools.combinations(key, r):
                l = 1
                for d in S: l = l * d // math.gcd(l, d)
                s += F((-1) ** r, l)
        _fc[key] = s
    return _fc[key]
def components(rat):
    """BFS on the graph of recorded ratios. Returns (comp, rel): comp[k] = component id, rel[k] = v_k / v_root."""
    adj = {k: [] for k in range(K)}
    for (i, j), r in rat.items():
        adj[i].append((j, r)); adj[j].append((i, 1 / r))
    comp = [None] * K; rel = [None] * K
    for s in range(K):
        if comp[s] is not None: continue
        comp[s] = s; rel[s] = F(1); stack = [s]
        while stack:
            a = stack.pop()
            for b, r in adj[a]:
                if comp[b] is None:
                    comp[b] = s; rel[b] = rel[a] * r; stack.append(b)
                elif rel[b] != rel[a] * r:
                    return None
    return comp, rel
def bound(idx, rat, star):
    cr = components(rat)
    if cr is None: return None
    comp, rel = cr
    top = comp[K - 1]
    # x_k = s[comp k] / rel[k];  s[top] fixed so that x_{K-1} = 1;  free scalars: least solution of x_i >= x_j (i < j)
    s = {c: F(0) for c in set(comp)}; s[top] = rel[K - 1]
    for _ in range(K + 1):
        ch = False
        for i in range(K):
            if comp[i] == top: continue
            for j in range(i + 1, K):
                need = s[comp[j]] * rel[i] / rel[j]
                if s[comp[i]] < need: s[comp[i]] = need; ch = True
        if not ch: break
    else:
        return None                      # still changing after K+1 passes: positive cycle, infeasible
    x = [s[comp[k]] / rel[k] for k in range(K)]
    if x[K - 1] != 1 or any(x[i] < x[j] for i in range(K) for j in range(i + 1, K)): return None
    tot = F(0)
    for i in range(K):
        known = []; other = []
        for j in range(i + 1, K):
            if comp[i] == comp[j]:
                r = rel[j] / rel[i]
                if r <= 1 or r.denominator < 2: return None
                if (i, j) in star and r.numerator <= B: return None
                known.append(r.numerator)
            else:
                processed = POS[(i, j)] < idx
                if processed: assert (i, j) in star
                other.append((j, CB if processed else C3))
        t = favoid(known)
        if other:
            jst, cst = min(other)
            for j, c in other:
                if j != jst: t *= c
            t *= max(cst * x[i], x[jst])
        else:
            t *= x[i]
        tot += t
    return tot
st = dict(nodes=0, pruned=0, infeasible=0, fulldepth=0, unresolved=0)
bad = []
def dfs(idx, rat, star):
    st['nodes'] += 1
    lb = bound(idx, rat, star)
    if lb is None: st['infeasible'] += 1; return
    if idx == len(PAIRS): st['fulldepth'] += 1
    if lb >= Q: st['pruned'] += 1; return
    if idx == len(PAIRS): st['unresolved'] += 1; bad.append((lb, dict(rat), set(star))); return
    i, j = PAIRS[idx]
    comp, _ = components(rat)
    if comp[i] == comp[j]: dfs(idx + 1, rat, star); return
    for fr in FR:
        r2 = dict(rat); r2[(i, j)] = fr; dfs(idx + 1, r2, star)
    dfs(idx + 1, rat, star | {(i, j)})
dfs(0, {}, frozenset())
print('bb22 K=%d q=%s B=%d' % (K, Q, B), st, flush=True)
for lb, rat, star in sorted(bad, key=lambda z: z[0])[:5]:
    print('  unresolved', lb, float(lb), {k: str(v) for k, v in rat.items()}, sorted(star))
