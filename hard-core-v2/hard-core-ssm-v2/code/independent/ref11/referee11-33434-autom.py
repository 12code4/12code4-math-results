"""Referee 11 (3^2.4.3.4), 2026-12-05: own free-walk enumerator and own suffix automaton on the TRUE
geometry (referee11-33434-geometry.py), written from paper/draft.tex §2 (Def. 2.2, T^+), §5 (suffix
automata, Lemma 5.4) and §8 (rank strings), without reading arch_free's automaton code paths.

Rule: a walk entering v_i (i >= 1) from v_{i-1}; the forward neighbours of v_i get positions 1..4
counter-clockwise starting after the back edge (true Euclidean angles); rank = RS[pos-1].  A walk is
cut at v_j if some v_i with 1 <= i <= j-2 is adjacent to v_j and rank_i(v_{i+1}) < rank_i(v_j).
Automaton: state = stored suffix u_0..u_L up to translation (L Z^2), plus the class of u_0 (implicit in
the labels).  Step to X: reject if X is stored, or a kill by a stored u_t, 1 <= t <= L-1.  Then drop
the oldest while (#stored steps) + graph-dist(oldest, X) > K.  Roots: one empty suffix per class.

Usage:
  python3 referee11-33434-autom.py brute RS N            counts from every class (and all 24 RS if RS=all)
  python3 referee11-33434-autom.py autom RS K [Pfile]    states, transitions, degree histogram,
                                                         unweighted / weighted Perron roots
  python3 referee11-33434-autom.py replay RSWALK RSAUT K N   replay walks of rule RSWALK in the automaton of RSAUT
"""
import sys, os, itertools, importlib.util, time
from collections import deque

_here = os.path.dirname(os.path.abspath(__file__))
_spec = importlib.util.spec_from_file_location("geo", os.path.join(_here, "referee11-33434-geometry.py"))
geo = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(geo)
geo.init()
NB0 = geo.NB0                       # NB0[c] = ccw list of neighbours of (0,0,c) as (di,dj,c')
IDX = [{w: k for k, w in enumerate(NB0[c])} for c in range(4)]
ADJ = [set(NB0[c]) for c in range(4)]


def nbrs(v):
    i, j, c = v
    return [(i + a, j + b, cc) for (a, b, cc) in NB0[c]]


def rel(v, u):
    """position of v relative to u, as a key in u's class tables"""
    return (v[0] - u[0], v[1] - u[1], v[2])


def rank(RS, prev, cur, nxt):
    c = cur[2]
    p = (IDX[c][rel(nxt, cur)] - IDX[c][rel(prev, cur)]) % 5
    assert p != 0
    return RS[p - 1]


def killed(RS, walk, X, posmap):
    """X appended to walk = v_0..v_n: kill by some v_i, 1 <= i <= n-1, adjacent to X"""
    n = len(walk) - 1
    for w in nbrs(X):
        i = posmap.get(w)
        if i is None or i < 1 or i > n - 1:
            continue
        if rank(RS, walk[i - 1], walk[i], walk[i + 1]) < rank(RS, walk[i - 1], walk[i], X):
            return True
    return False


def brute(RS, N, c):
    cnt = [0] * (N + 1)
    walk = [(0, 0, c)]
    posmap = {walk[0]: 0}

    def rec():
        n = len(walk) - 1
        cnt[n] += 1
        if n == N:
            return
        for X in nbrs(walk[-1]):
            if X in posmap or killed(RS, walk, X, posmap):
                continue
            posmap[X] = n + 1; walk.append(X)
            rec()
            walk.pop(); del posmap[X]
    rec()
    return cnt


# ---- graph distances (BFS from each class representative) ----
_DIST = {}


def dist_table(K):
    if K in _DIST:
        return _DIST[K]
    tabs = []
    for c in range(4):
        s = (0, 0, c)
        D = {s: 0}
        Q = deque([s])
        while Q:
            v = Q.popleft()
            if D[v] >= K + 1:
                continue
            for w in nbrs(v):
                if w not in D:
                    D[w] = D[v] + 1; Q.append(w)
        tabs.append(D)
    _DIST[K] = tabs
    return tabs


def gdist(tabs, u, X, K):
    return tabs[u[2]].get(rel(X, u), K + 5)


def normalize(suf):
    u0 = suf[0]
    return tuple((v[0] - u0[0], v[1] - u0[1], v[2]) for v in suf)


def step(RS, K, tabs, suf, o):
    """suffix suf = (u_0..u_L) (absolute or normalized), out-edge index o at u_L.  Returns new normalized
    suffix or None if rejected."""
    cur = suf[-1]
    X = nbrs(cur)[o]
    if X in suf:
        return None
    L = len(suf) - 1
    for t in range(1, L):
        if rel(X, suf[t]) in ADJ[suf[t][2]]:
            if rank(RS, suf[t - 1], suf[t], suf[t + 1]) < rank(RS, suf[t - 1], suf[t], X):
                return None
    new = suf + (X,)
    n = L + 1
    s0 = 0
    while (n - s0) + gdist(tabs, new[s0], X, K) > K:
        s0 += 1
    assert s0 < n
    return normalize(new[s0:])


def build(RS, K):
    tabs = dist_table(K)
    ids = {}
    keys = []
    for c in range(4):
        k = ((0, 0, c),)
        ids[k] = len(keys); keys.append(k)
    trans = []          # list of dicts o -> dst
    q = 0
    while q < len(keys):
        suf = keys[q]
        d = {}
        for o in range(5):
            ns = step(RS, K, tabs, suf, o)
            if ns is None:
                continue
            if ns not in ids:
                ids[ns] = len(keys); keys.append(ns)
            d[o] = ids[ns]
        trans.append(d)
        q += 1
    return keys, ids, trans


def perron(trans, weights=None, nroot=4, its=20000, tol=1e-14):
    import numpy as np
    from scipy.sparse import csr_matrix
    n = len(trans)
    rows, cols = [], []
    for s in range(nroot, n):
        for o, t in trans[s].items():
            assert t >= nroot, "edge into a root"
            rows.append(s - nroot); cols.append(t - nroot)
    m = n - nroot
    M = csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(m, m))
    deg = np.array([len(trans[s]) for s in range(nroot, n)])
    w = np.ones(m) if weights is None else np.array([weights[d] for d in deg])
    x = np.ones(m)
    lo = hi = 0
    for it in range(its):
        y = w * (M @ x)
        y = 0.5 * x + y            # shift to kill periodicity: eigenvalue rho + 0.5
        with np.errstate(divide='ignore', invalid='ignore'):
            r = np.where(x > 1e-250, y / x, np.nan)
        lo, hi = np.nanmin(r) - 0.5, np.nanmax(r) - 0.5
        x = y / y.max()
        if hi - lo < tol * hi:
            break
    return lo, hi, it


def replay(RSW, RSA, K, N, c, keys, ids, trans):
    """enumerate free walks of rule RSW from class c up to length N; follow the automaton of rule RSA.
    Count nodes, rejected steps, state mismatches (history-trimmed suffix vs automaton target), degree
    violations."""
    tabs = dist_table(K)
    stats = dict(nodes=0, rejected=0, mismatch=0, degviol=0)
    walk = [(0, 0, c)]
    posmap = {walk[0]: 0}

    def rec(state, s0):
        n = len(walk) - 1
        if n == N:
            return
        nchild = 0
        for o, X in enumerate(nbrs(walk[-1])):
            if X in posmap or killed(RSW, walk, X, posmap):
                continue
            nchild += 1
            stats['nodes'] += 1
            t = trans[state].get(o)
            if t is None:
                stats['rejected'] += 1
                continue
            s1 = s0
            while (n + 1 - s1) + gdist(tabs, walk[s1] if s1 <= n else X, X, K) > K:
                s1 += 1
            hist = normalize(tuple(walk[s1:]) + (X,))
            if ids.get(hist) != t:
                stats['mismatch'] += 1
                continue
            posmap[X] = n + 1; walk.append(X)
            rec(t, s1)
            walk.pop(); del posmap[X]
        if nchild > len(trans[state]):
            stats['degviol'] += 1
    rec(c, 0)
    return stats


def main():
    mode = sys.argv[1]
    t0 = time.time()
    if mode == "brute":
        RS, N = sys.argv[2], int(sys.argv[3])
        rules = ["".join(p) for p in itertools.permutations("0123")] if RS == "all" else [RS]
        for r in rules:
            RSi = [int(ch) for ch in r]
            out = [brute(RSi, N, c) for c in range(4)]
            for c in range(4):
                print(f"brute R={r} class {c}: " + " ".join(map(str, out[c])))
        print(f"time {time.time() - t0:.1f}s")
    elif mode == "autom":
        RS, K = sys.argv[2], int(sys.argv[3])
        RSi = [int(ch) for ch in RS]
        keys, ids, trans = build(RSi, K)
        n = len(keys)
        ne = sum(len(t) for t in trans)
        hist = [0] * 6
        for t in trans:
            hist[len(t)] += 1
        intoroot = sum(1 for t in trans for d in t.values() if d < 4)
        maxnr = max(len(t) for t in trans[4:])
        print(f"own autom R={RS} K={K}: states={n} (roots 4) edges={ne} edge-into-root={intoroot} max-nonroot-deg={maxnr} deg-hist: {' '.join(map(str, hist))}  ({time.time() - t0:.1f}s)")
        lo, hi, it = perron(trans)
        print(f"  unweighted Perron(M') [{lo:.12f}, {hi:.12f}] its={it}")
        if len(sys.argv) > 4:
            P = [0] + [int(x) for x in sys.argv[4].split(",")]
            wts = [p / 2 ** 40 for p in P] + [0] * 6
            lo, hi, it = perron(trans, wts)
            print(f"  weighted Perron(diag(P/2^40) M') P={sys.argv[4]} [{lo:.12f}, {hi:.12f}] its={it}")
    elif mode == "replay":
        RSW, RSA, K, N = sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5])
        keys, ids, trans = build([int(ch) for ch in RSA], K)
        print(f"automaton R={RSA} K={K}: {len(keys)} states")
        for c in range(4):
            st = replay([int(ch) for ch in RSW], [int(ch) for ch in RSA], K, N, c, keys, ids, trans)
            # automaton path counts from root c
            cnt = [0] * (N + 1); vec = {c: 1}
            for m in range(N + 1):
                cnt[m] = sum(vec.values())
                nv = {}
                for s, a in vec.items():
                    for t in trans[s].values():
                        nv[t] = nv.get(t, 0) + a
                vec = nv
            print(f"  walks R={RSW} class {c} n<={N}: {st}; automaton counts a_n: {' '.join(map(str, cnt))}")
        print(f"time {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
