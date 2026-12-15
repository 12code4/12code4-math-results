"""Erdős #708 (2026-12-13): exact class maxima inside 𝒮 (primes, prime squares, semiprimes) for n <= 11.

Extends notes/large-n-lower-opus.md §4.4 (classmax, n <= 8) and verify-g7/refA/src/classmax7.py (n = 7).
By (★) of Theorem S, for A in 𝒮 and every window:  h <= 2n - Δ,  Δ = n_L + Y + |Λ|, where
  edges = semiprimes pq, loops = prime squares p², singletons = primes;
  Y = Σ_classes (|V_t| - 1) over a partition of the edge set into classes (any partition allowed: a superset
      of what a window realises);
  heavy H = an independent set of loopless vertices; Λ = light loopless p with deg(p) - c0_p >= 2,
  c0_p = number of classes containing p.
value(structure) := 2n - min_{partition, H} Δ is an upper bound for max_I h over all A of that shape.
Facts used:
  * value is additive over connected components (Y, Λ, n_L are), and a singleton or an isolated loop adds
    exactly +1 to n and to Δ, i.e. +1 to value (Theorem S note: a singleton can only raise Λ; we bound by +1).
  * cheap bound: Y >= V - comp, so value <= n + cyc (cyc = e - V + comp).
  * connected, V >= 8, e + l = m <= 11: value <= m + (e - 7) <= 2m - 7 <= η(m)  (η = hub-model maxima).
So it suffices to compute value exactly for connected graphs on <= 7 vertices (networkx graph atlas, all
graphs up to 7 nodes) with loops on their vertices, m = e + l <= NMAX, whenever m + cyc > η(m); then combine
components by a knapsack over m.  Output: classmax(n) for n = 1..NMAX and the extremal structures.
"""
import itertools, sys
import networkx as nx

NMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 11
ETA = [0, 1, 2, 4, 5, 6, 8, 9, 11, 12, 14, 15, 17, 18, 20, 22, 23]   # η(n), notes §3 table, n = 0..16


def min_delta(nv, edges, loops, cap):
    """exact min Δ over partitions of edges and heavy sets; returns min(minΔ, cap) (search pruned at cap)."""
    deg = [0] * nv
    for a, b in edges:
        deg[a] += 1; deg[b] += 1
    loopless = [v for v in range(nv) if v not in loops]
    heavies = []
    for r in range(len(loopless) + 1):
        for H in itertools.combinations(loopless, r):
            Hs = set(H)
            if all(not (a in Hs and b in Hs) for a, b in edges):
                heavies.append(Hs)
    nL = len(loops)
    best = [cap]
    classes = []          # list of vertex sets
    E = list(edges)

    def leaf(Y):
        c0 = [0] * nv
        for vs in classes:
            for v in vs:
                c0[v] += 1
        cand = [v for v in loopless if deg[v] - c0[v] >= 2]
        lam = min(sum(1 for v in cand if v not in H) for H in heavies)
        d = nL + Y + lam
        if d < best[0]:
            best[0] = d

    def dfs(i, Y):
        if nL + Y >= best[0]:
            return
        if i == len(E):
            leaf(Y); return
        a, b = E[i]
        for vs in classes:
            add = (a not in vs) + (b not in vs)
            newv = [v for v in (a, b) if v not in vs]
            for v in newv: vs.add(v)
            dfs(i + 1, Y + add)
            for v in newv: vs.discard(v)
        classes.append({a, b})
        dfs(i + 1, Y + 1)
        classes.pop()

    dfs(0, 0)
    return best[0]


def main():
    conn = {}             # m -> (best value, example)
    computed = 0
    for G in nx.graph_atlas_g()[1:]:
        if not nx.is_connected(G):
            continue
        nv = G.number_of_nodes(); e = G.number_of_edges()
        if e > NMAX:
            continue
        G = nx.convert_node_labels_to_integers(G)
        edges = [tuple(sorted(x)) for x in G.edges()]
        cyc = e - nv + 1
        # loops up to automorphism would suffice; all subsets is fine at this size
        for l in range(0, NMAX - e + 1):
            m = e + l
            if m == 0:
                continue
            for L in itertools.combinations(range(nv), l):
                if nv == 1 and e == 0 and l == 0:
                    continue
                cheap = m + cyc
                if cheap <= conn.get(m, (0,))[0]:
                    continue                  # Y >= V - 1 already caps value at the current record
                # exact value (prune: only need to know if > current record or > η)
                target = max(conn.get(m, (0,))[0], 0)
                cap = 2 * m - target          # min Δ >= cap means value <= target: no new record
                d = min_delta(nv, edges, set(L), cap)
                computed += 1
                val = 2 * m - d
                if val > target:
                    conn[m] = (val, (nv, edges, L))
    # singletons (prime elements) and isolated loops: connected structures of value exactly 1 with m = 1
    if conn.get(1, (0,))[0] < 1:
        conn[1] = (1, ('singleton',))
    # knapsack over components
    best = [0] * (NMAX + 1); how = [None] * (NMAX + 1)
    for n in range(1, NMAX + 1):
        for m in range(1, n + 1):
            if m in conn and best[n - m] + conn[m][0] > best[n]:
                best[n] = best[n - m] + conn[m][0]; how[n] = m
    print("# exact values computed:", computed)
    for m in range(7, NMAX + 1):
        print("V>=8 connected bound m=%d: 2m-7 = %d <= record %d: %s" % (m, 2*m-7, conn[m][0], 2*m-7 <= conn[m][0]))
    for m in sorted(conn):
        print("conn m=%d value=%d example=%s" % (m, conn[m][0], conn[m][1]))
    for n in range(1, NMAX + 1):
        parts = []; k = n
        while k > 0:
            parts.append(how[k]); k -= how[k]
        print("classmax(%d) = %d   eta = %d   components m = %s" % (n, best[n], ETA[n], parts))


if __name__ == "__main__":
    main()
