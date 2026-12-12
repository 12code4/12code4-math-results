"""R46 (referee of Theorem C): independent re-derivation of Theorem S section 4.4 for n <= 7, no prime elements.
For a graph G with loops (edges = semiprimes pq, loops = prime squares p^2), Theorem S (*) gives
h <= 2n - Delta(partition, labelling), Delta = n_L + Y + |Lambda|, Y = sum_t (|V_t| - 1),
Lambda = {light, loopless p : deg(p) - c0_p >= 2}. A heavy set must be independent and loopless.
For each partition we pick the labelling minimising |Lambda| (largest independent subset of the
Lambda-candidates made heavy), so we compute max_G (2n - min Delta) over ALL graphs on VMAX labelled
vertices (isolated vertices allowed, loops w.l.o.g. on vertices 0..n_L-1; no isomorphism reduction,
no code shared with large_n_classmax.py).
Usage: python r46_classmax_claude.py NMAX VMAX"""
import itertools, sys, time


def set_partitions(items):
    if not items:
        yield []
        return
    first, rest = items[0], items[1:]
    for p in set_partitions(rest):
        yield [[first]] + p
        for i in range(len(p)):
            yield p[:i] + [[first] + p[i]] + p[i + 1:]


PARTS = {}


def parts_of(k):
    if k not in PARTS:
        PARTS[k] = list(set_partitions(list(range(k))))
    return PARTS[k]


def max_indep(cands, adj):
    cl = list(cands)
    for r in range(len(cl), 0, -1):
        for S in itertools.combinations(cl, r):
            if all(b not in adj[a] for a, b in itertools.combinations(S, 2)):
                return r
    return 0


def min_delta(V, E, loops):
    deg = [0] * V
    adj = [set() for _ in range(V)]
    for u, v in E:
        deg[u] += 1; deg[v] += 1; adj[u].add(v); adj[v].add(u)
    best = None
    for part in parts_of(len(E)):
        c0 = [0] * V
        Y = 0
        for cl in part:
            vs = set()
            for i in cl:
                vs.update(E[i])
            Y += len(vs) - 1
            for x in vs:
                c0[x] += 1
        cands = [p for p in range(V) if p not in loops and deg[p] - c0[p] >= 2]
        lam = len(cands) - max_indep(cands, adj)
        d = len(loops) + Y + lam
        if best is None or d < best:
            best = d
    return best


def rank(V, E):
    par = list(range(V))

    def f(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    r = 0
    for u, v in E:
        a, b = f(u), f(v)
        if a != b:
            par[a] = b
            r += 1
    return r  # = V_E - comp_E


def main():
    NMAX = int(sys.argv[1]); VMAX = int(sys.argv[2])
    t0 = time.time()
    best = {}; checked = 0; seen = 0
    pairs = list(itertools.combinations(range(VMAX), 2))
    for n in range(1, NMAX + 1):
        for nl in range(0, min(n, VMAX) + 1):
            loops = tuple(range(nl))
            ls = set(loops)
            for E in itertools.combinations(pairs, n - nl):
                seen += 1
                ub = 2 * n - (nl + rank(VMAX, E))
                if ub <= best.get(n, (0,))[0]:
                    continue
                md = min_delta(VMAX, list(E), ls)
                checked += 1
                val = 2 * n - md
                if val > best.get(n, (0,))[0]:
                    best[n] = (val, E, loops)
    for n in sorted(best):
        print("n=%d  max(2n - min Delta) = %d  attained by edges=%s loops=%s"
              % (n, best[n][0], best[n][1], best[n][2]))
    print("graphs seen %d, partition-checked %d, VMAX=%d, %.1fs" % (seen, checked, VMAX, time.time() - t0))


if __name__ == "__main__":
    main()
