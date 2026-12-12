# hall19 probe (NOT a proof run): a window-free, data-driven Hall certificate at one feasible (n, M), using the
# actual GS(M; 2n-2) data instead of the worst-case parameters of the D-method.  See notes.md, section 4.
#  values that can lie in a least violator: hard pieces p with floor(M/p) <= n + Dtot - 1
#  |V| <= 2 small values (V enumerated) + any set R of big classes: for every R,
#     U0(V) + sum_R l_i - sum_{i<j in R} o_ij >= min(dem_G(V) + sum_R mu_i, n + E2(V))           (*)
#   U0 = window-free lower bound of |U_V| (floor/ceil inclusion-exclusion), l_i = floor(M/b_i) - sum_v ceil(M/lcm(b_i,v)),
#   o_ij = ceil(M/lcm(b_i,b_j)), mu_i = class size in G (cap n).  max over R of a supermodular function = one min cut;
#   the min of the two right-hand sides is handled by theta in a grid (theta g1 + (1-theta) g2 >= 0 suffices).
#  |V| >= 3: every triple of eligible small values has Bonferroni union >= n + Dtot.
# usage: probe.py n M [n M ...]
import sys, time, math
from math import gcd
from fractions import Fraction as F
import gsfast, gscore
def lcm(a, b): return a // gcd(a, b) * b
def cdiv(a, b): return -(-a // b)
class Dinic:
    def __init__(s, N): s.N = N; s.g = [[] for _ in range(N)]
    def add(s, u, v, c):
        s.g[u].append([v, c, len(s.g[v])]); s.g[v].append([u, 0, len(s.g[u]) - 1])
    def flow(s, S, T):
        tot = 0
        while True:
            lv = [-1] * s.N; lv[S] = 0; q = [S]
            for u in q:
                for v, c, _ in s.g[u]:
                    if c > 0 and lv[v] < 0: lv[v] = lv[u] + 1; q.append(v)
            if lv[T] < 0: return tot
            it = [0] * s.N
            def dfs(u, f):
                if u == T: return f
                while it[u] < len(s.g[u]):
                    e = s.g[u][it[u]]; v, c, r = e
                    if c > 0 and lv[v] == lv[u] + 1:
                        d = dfs(v, min(f, c))
                        if d > 0:
                            e[1] -= d; s.g[v][r][1] += d; return d
                    it[u] += 1
                return 0
            while True:
                f = dfs(S, 10 ** 18)
                if f == 0: break
                tot += f
def min_submod(a, o):
    """min over R of sum_{i in R} a_i - sum_{i<j in R} o_ij  (o_ij >= 0, integers)."""
    m = len(a)
    if m == 0: return 0
    const = 0; S, T = m, m + 1; D = Dinic(m + 2)
    ap = list(a)
    for (i, j), w in o.items():         # -w x_i x_j = -w x_j + w x_j (1 - x_i)
        ap[j] -= w; D.add(j, i, w)
    for i in range(m):
        if ap[i] >= 0: D.add(i, T, ap[i])
        else: const += ap[i]; D.add(S, i, -ap[i])
    return const + D.flow(S, T)
def probe(n, M, thetas=(F(0), F(1, 4), F(1, 2), F(3, 4), F(1))):
    t0 = time.time(); r = 2 * n - 2; tau2 = M          # p > tau  <=>  2n p > M
    G = gsfast.gs(n, M)
    if not G or G[-1] != M: return dict(n=n, M=M, feasible=False)
    ps = gscore.primes_upto(r)
    small_el = {}; big = {}; E2tot = 0
    for a in G:
        b, c = gsfast.pieces(n, M, a, ps)
        hard = [x for x in (b, c) if 2 * n * x > M]
        if b >= 2 * n:
            big[b] = big.get(b, 0) + 1           # c <= tau for big beta (Lemma S); one hard piece
        else:
            small_el[a] = hard
            if len(hard) == 2: E2tot += 1
    tG = time.time() - t0
    Dtot = min(E2tot, n); kmax = n + Dtot
    elig = lambda p: M // p <= kmax - 1
    sv = sorted({x for h in small_el.values() for x in h if elig(x)})
    bv = sorted(b for b in big if elig(b))
    mu = {b: min(big[b], n) for b in bv}
    # demand of small value sets: per value and per pair
    d1 = {v: 0 for v in sv}; pairdem = {}
    for a, h in small_el.items():
        hs = [x for x in h if x in d1]
        for x in hs: d1[x] += 1
        if len(h) == 2 and h[0] in d1 and h[1] in d1:
            key = tuple(sorted(h)); pairdem[key] = pairdem.get(key, 0) + 1
    def E2(V):
        Vs = set(V); return sum(1 for a, h in small_el.items() if len(h) == 2 and h[0] in Vs and h[1] in Vs)
    o = {}
    for i in range(len(bv)):
        for j in range(i + 1, len(bv)):
            w = cdiv(M, lcm(bv[i], bv[j]))
            if w > 0: o[(i, j)] = w
    def certV(V):
        if len(V) == 0: U0 = 0; dem = 0; e2 = 0
        elif len(V) == 1: U0 = M // V[0]; dem = d1[V[0]]; e2 = E2(V)
        else:
            v, w = V; U0 = M // v + M // w - cdiv(M, lcm(v, w)); dem = d1[v] + d1[w] - 0; e2 = E2(V)
        cap = n + e2
        if U0 >= cap: return True
        l = [M // b - sum(cdiv(M, lcm(b, v)) for v in V) for b in bv]
        for th in thetas:
            # th*(U0 - dem + sum(l - mu) - sum o) + (1-th)*(U0 - cap + sum l - sum o) >= 0 for all R
            k0 = th * (U0 - dem) + (1 - th) * (U0 - cap)
            den = th.denominator
            a = [int((l[i] - th * mu[bv[i]]) * den) for i in range(len(bv))]
            oo = {k: w * den for k, w in o.items()}
            if F(min_submod(a, oo), den) + k0 >= 0: return True
        return False
    fails = []
    nV = 0
    for V in [()] + [(v,) for v in sv]:
        nV += 1
        if not certV(V): fails.append(V)
    pairs_checked = 0
    for i in range(len(sv)):
        for j in range(i + 1, len(sv)):
            v, w = sv[i], sv[j]
            pairs_checked += 1
            if not certV((v, w)): fails.append((v, w))
    tP = time.time() - t0 - tG
    # triples: Bonferroni union >= kmax for every triple of eligible small values
    bad3 = 0; worst3 = None
    fl = {v: M // v for v in sv}
    for i in range(len(sv)):
        for j in range(i + 1, len(sv)):
            u2 = fl[sv[i]] + fl[sv[j]] - cdiv(M, lcm(sv[i], sv[j]))
            for k in range(j + 1, len(sv)):
                x = sv[k]
                u3 = u2 + fl[x] - cdiv(M, lcm(sv[i], x)) - cdiv(M, lcm(sv[j], x))
                if worst3 is None or u3 < worst3: worst3 = u3
                if u3 < kmax: bad3 += 1
    t3 = time.time() - t0 - tG - tP
    return dict(n=n, M=M, feasible=True, G=len(G), Dtot=E2tot, kmax=kmax, small=len(sv), big=len(bv),
                bigmu_max=max(mu.values()) if mu else 0, Vfail=len(fails), Vex=fails[:6], pairs=pairs_checked,
                worst3=worst3, bad3=bad3, tG=round(tG, 2), tP=round(tP, 2), t3=round(t3, 2))
if __name__ == '__main__':
    a = list(map(int, sys.argv[1:]))
    for n, M in zip(a[::2], a[1::2]):
        print(probe(n, M), flush=True)
