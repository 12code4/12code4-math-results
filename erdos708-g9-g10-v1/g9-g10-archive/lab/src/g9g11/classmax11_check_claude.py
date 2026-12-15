"""Second check of classmax11_claude.py (2026-12-13): for every connected atlas graph (V <= 7) with loops,
m = e + l in {9, 10, 11} and cheap bound m + cyc above η(m), recompute min Δ with refA's unpruned
min_delta (verify-g7/refA/src/classmax7.py, all set partitions) and report max value per m."""
import itertools, sys, importlib.util
import networkx as nx
spec = importlib.util.spec_from_file_location("cm7", "verify-g7/refA/src/classmax7.py")
cm7 = importlib.util.module_from_spec(spec); spec.loader.exec_module(cm7)
ETA = {9: 12, 10: 14, 11: 15}
for m in (9, 10, 11):
    mx = 0; cnt = 0
    for G in nx.graph_atlas_g()[1:]:
        if not nx.is_connected(G) or G.number_of_edges() > m: continue
        G = nx.convert_node_labels_to_integers(G)
        nv, e = G.number_of_nodes(), G.number_of_edges()
        edges = [tuple(sorted(x)) for x in G.edges()]
        if m + (e - nv + 1) <= ETA[m]: continue
        for L in itertools.combinations(range(nv), m - e):
            cnt += 1
            mx = max(mx, 2 * m - cm7.min_delta(edges, set(L)))
    print("m=%d structures above cheap bound: %d  max value %d  eta %d" % (m, cnt, mx, ETA[m]), flush=True)
