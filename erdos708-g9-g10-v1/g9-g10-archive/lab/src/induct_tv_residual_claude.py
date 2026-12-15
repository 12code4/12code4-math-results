"""Erdős #708, induction lane (2026-12-02): per-prime count bound T on the residual of Theorem SR.

For an n-set A with max A = M and demand e_p = v_p(prod A), let H_p = least k such that the k largest
values of min(v_p(t), e_p) over t in [1, M] sum to >= e_p, and T(A) = sum_p H_p.
Claim [proved, elementary]: h(A, I) <= T(A) for every window I of length M (the sorted p-valuations of
any window dominate those of [1, M] termwise, by level counts; take the union of the per-prime picks).

For given n and a list of M, computes max T over all n-sets A inside GS(M; 2n-2) with max A = M,
by an exact DP over demand vectors.  Usage: --n 11 --Ms 36,40,...
"""
import sys, argparse, time
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from induct_lp_gs_claude import gs_list, primes_upto, factor

def Hp(p, e, M):
    vals = []
    for t in range(1, M + 1):
        v = 0
        while t % p == 0: t //= p; v += 1
        if v: vals.append(min(v, e))
    vals.sort(reverse=True)
    s = 0
    for k, v in enumerate(vals, 1):
        s += v
        if s >= e: return k
    return 10**9

def maxT(n, M):
    r = 2 * n - 2
    G = gs_list(M, r)
    if M not in G or len(G) < n: return None
    ps = primes_upto(r)
    idx = {p: i for i, p in enumerate(ps)}
    def vec(d):
        v = [0] * len(ps)
        for p, k in factor(d, ps).items(): v[idx[p]] += k
        return tuple(v)
    rest = [vec(d) for d in G if d != M]
    states = {vec(M): None}          # states after choosing M; then choose n-1 of rest
    layers = [set([vec(M)])]
    # DP: layer k = set of demand vectors using M and k elements of rest (order: elements processed one by one)
    cur = [set() for _ in range(n)]; cur[0].add(vec(M))
    for v in rest:
        for k in range(n - 1, 0, -1):
            add = {tuple(a + b for a, b in zip(s, v)) for s in cur[k - 1]}
            cur[k] |= add
    cache = {}
    def H(i, e):
        if e == 0: return 0
        if (i, e) not in cache: cache[(i, e)] = Hp(ps[i], e, M)
        return cache[(i, e)]
    best, arg = -1, None
    for s in cur[n - 1]:
        T = sum(H(i, e) for i, e in enumerate(s))
        if T > best: best, arg = T, s
    return best, len(G), len(cur[n - 1]), dict((ps[i], e) for i, e in enumerate(arg) if e)

def maxT_merged(n, M):
    """Same maximum as maxT, faster: primes p with p*p > M have m_p(e) = e (every multiple in [1, M]
    has v_p = 1), so their total is additive; keep, for each demand vector on the small primes,
    only the largest total over the large primes."""
    r = 2 * n - 2
    G = gs_list(M, r)
    if M not in G or len(G) < n: return None
    ps = primes_upto(r)
    small = [p for p in ps if p * p <= M]; idx = {p: i for i, p in enumerate(small)}
    def vec(d):
        v = [0] * len(small); big = 0
        for p, k in factor(d, ps).items():
            if p in idx: v[idx[p]] += k
            else: big += k
        return tuple(v), big
    vM, bM = vec(M)
    rest = [vec(d) for d in G if d != M]
    cur = [dict() for _ in range(n)]; cur[0][vM] = bM
    for v, b in rest:
        for k in range(n - 1, 0, -1):
            tgt = cur[k]
            for s0, b0 in cur[k - 1].items():
                key = tuple(x + y for x, y in zip(s0, v)); val = b0 + b
                if tgt.get(key, -1) < val: tgt[key] = val
    cache = {}
    def H(i, e):
        if e == 0: return 0
        if (i, e) not in cache: cache[(i, e)] = Hp(small[i], e, M)
        return cache[(i, e)]
    best, arg = -1, None
    for s0, b0 in cur[n - 1].items():
        T = sum(H(i, e) for i, e in enumerate(s0)) + b0
        if T > best: best, arg = T, (s0, b0)
    e = dict((small[i], x) for i, x in enumerate(arg[0]) if x); e["large"] = arg[1]
    return best, len(G), len(cur[n - 1]), e

if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--n", type=int); ap.add_argument("--Ms", type=str)
    ap.add_argument("--merged", action="store_true")
    a = ap.parse_args(); t0 = time.time(); worst = 0
    for M in map(int, a.Ms.split(",")):
        res = (maxT_merged if a.merged else maxT)(a.n, M)
        if res is None: print(f"M={M} not feasible", flush=True); continue
        T, g, ns, e = res; worst = max(worst, T)
        print(f"M={M} |GS|={g} states={ns} maxT={T} {'OK' if T <= 2*a.n else 'OVER'} worst-demand={e}", flush=True)
    print(f"n={a.n} max T over listed M = {worst} (2n = {2*a.n}) time={time.time()-t0:.0f}s")
