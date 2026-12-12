"""refA: independent check of Theorem S section 4.4 for n = 7 (input to Theorem C (C2) and Corollary K4).

(★): for A in S = {p^2, pq} (no prime elements; primes are handled by Lemma A(a)) and any window,
   h <= 2n - Delta,  Delta = n_L + Y + |Lambda|,
   Y = sum over classes (|V_t| - 1)   (classes = a partition of the edge set; any partition allowed),
   Lambda = light, loopless vertices p with deg(p) - c0_p >= 2  (c0_p = number of classes containing p),
   heavy vertices: an independent set of loopless vertices (p^2 > M); all others light.
Claim checked: max over 7-element structures of (14 - min_{partition, heavy set} Delta) <= 9.

Reduction used (proved in the report): Y >= V - c for every partition, so 14 - Delta <= 7 + cyc(G), where cyc is the
cyclomatic number of the edge graph.  Hence only graphs with cyc >= 3 can exceed 9; with at most 7 elements these
live on <= 6 vertices (K4 plus one element, or a connected 5-vertex 7-edge graph).  We nevertheless enumerate ALL
structures on 6 labelled vertices with 7 elements (edges + loops) whose cyc >= 3, and also report the max over all
structures with cyc <= 2 using the cheap bound, plus an exact min-Delta for a random sample of those.
"""
import itertools, random

V = 6
ALL_E = list(itertools.combinations(range(V), 2))


def set_partitions(items):
    if not items:
        yield []
        return
    first, rest = items[0], items[1:]
    for part in set_partitions(rest):
        for i in range(len(part)):
            yield part[:i] + [[first] + part[i]] + part[i + 1:]
        yield [[first]] + part


def components(vs, edges):
    par = {v: v for v in vs}
    def f(x):
        while par[x] != x:
            par[x] = par[par[x]]; x = par[x]
        return x
    for a, b in edges:
        par[f(a)] = f(b)
    return len({f(v) for v in vs})


def min_delta(edges, loops):
    verts = sorted({v for e in edges for v in e} | set(loops))
    deg = {v: 0 for v in verts}
    for a, b in edges:
        deg[a] += 1; deg[b] += 1
    loopless = [v for v in verts if v not in loops]
    # independent loopless heavy sets
    heavies = []
    for r in range(len(loopless) + 1):
        for H in itertools.combinations(loopless, r):
            Hs = set(H)
            if all(not (a in Hs and b in Hs) for a, b in edges):
                heavies.append(Hs)
    best = None
    for part in set_partitions(list(edges)):
        Y = 0; c0 = {v: 0 for v in verts}
        for cls in part:
            vt = {v for e in cls for v in e}
            Y += len(vt) - 1
            for v in vt:
                c0[v] += 1
        cand = [v for v in loopless if deg[v] - c0[v] >= 2]
        lam = min(sum(1 for v in cand if v not in H) for H in heavies)
        d = len(loops) + Y + lam
        if best is None or d < best:
            best = d
    return best


def main():
    n = 7
    worst = 0; worst_ex = None; checked = 0
    for e in range(1, 8):
        l = n - e
        for E in itertools.combinations(ALL_E, e):
            vs = sorted({v for ed in E for v in ed})
            cyc = e - len(vs) + components(vs, E)
            if cyc < 3:
                continue
            for L in itertools.combinations(range(V), l):
                checked += 1
                val = 2 * n - min_delta(list(E), set(L))
                if val > worst:
                    worst, worst_ex = val, (E, L)
    print('structures with cyc>=3 checked (labelled, 6 vertices):', checked)
    print('max 14 - minDelta over cyc>=3 structures:', worst, 'example', worst_ex)
    # sanity: exact on random cyc<=2 structures, compare with the cheap bound 7 + cyc
    random.seed(1)
    mx = 0
    for _ in range(3000):
        e = random.randint(1, 7); l = n - e
        E = random.sample(ALL_E, e)
        if l > V:
            continue
        L = random.sample(range(V), l)
        vs = sorted({v for ed in E for v in ed})
        cyc = e - len(vs) + components(vs, E)
        val = 2 * n - min_delta(E, set(L))
        assert val <= 7 + cyc, (E, L, val, cyc)
        mx = max(mx, val)
    print('random cyc-any sample: max', mx, '(cheap bound 7+cyc never violated)')
    # K4 alone (n = 6): Corollary K4 says 12 - minDelta = 7
    K4 = list(itertools.combinations(range(4), 2))
    print('K4: 12 - minDelta =', 12 - min_delta(K4, set()))


if __name__ == '__main__':
    main()
