"""Exact small-n maximum of the Theorem S upper bound over the class A ⊆ {pq, p^2} (edges+loops):
bound(G, partition) = 2n - Delta, Delta = nL + sum_t(|V_t|-1) + Lambda; the solver's T induces SOME partition
of the edge set into classes, so h <= 2n - min_{partitions} Delta. Report max_G (2n - min Delta) per n."""
import itertools, sys, time
def partitions(seq):
    if not seq: yield []; return
    first, rest = seq[0], seq[1:]
    for p in partitions(rest):
        yield [[first]] + p
        for i in range(len(p)):
            yield p[:i] + [[first] + p[i]] + p[i+1:]
def delta(V, heavy, edges, loops, part):
    deg = [0]*V
    for u,v in edges: deg[u]+=1; deg[v]+=1
    c = [0]*V; Y = 0
    for cl in part:
        vs = {x for e in cl for x in e}
        Y += len(vs) - 1
        for x in vs: c[x] += 1
    Lam = sum(1 for p in range(V) if p not in heavy and p not in loops and deg[p] - c[p] >= 2)
    return len(loops) + Y + Lam
eta = {1:1,2:2,3:4,4:5,5:6,6:8,7:9,8:11}
N = int(sys.argv[1]); VMAX = int(sys.argv[2])
t0 = time.time(); best = {}; checked = 0
for V in range(1, VMAX+1):
    for a in range(V+1):
        heavy = set(range(a)); light = list(range(a, V))
        pairs = [(u,v) for u,v in itertools.combinations(range(V),2) if not (u in heavy and v in heavy)]
        for n in range(1, N+1):
            for nl in range(0, min(n, len(light))+1):
                for loops in itertools.combinations(light, nl):
                    for E in itertools.combinations(pairs, n-nl):
                        used = {x for e in E for x in e} | set(loops)
                        if len(used) != V: continue
                        # quick bound: Y >= V_E - comp_E, Lambda >= 0
                        VE = {x for e in E for x in e}
                        par = {x:x for x in VE}
                        def f(x):
                            while par[x]!=x: x=par[x]
                            return x
                        for u,v in E: par[f(u)] = f(v)
                        comp = len({f(x) for x in VE})
                        quick = 2*n - (nl + len(VE) - comp)
                        if quick <= best.get(n,(0,))[0]: continue
                        md = min(delta(V, heavy, E, set(loops), p) for p in partitions(list(E)))
                        checked += 1
                        val = 2*n - md
                        if val > best.get(n,(0,))[0]: best[n] = (val, V, a, E, loops)
for n in sorted(best):
    print(n, "max bound", best[n][0], "eta", eta.get(n), best[n][1:])
print("partition-checked graphs:", checked, "%.1fs" % (time.time()-t0))
