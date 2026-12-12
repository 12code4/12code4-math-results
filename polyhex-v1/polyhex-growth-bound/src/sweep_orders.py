"""Task-1 sweep: critical growth of the R=2 window grammar for every non-root neighbour
order (all 720 permutations are built; the free list of a non-root node never contains
d_2, d_3, d_4, so the system only depends on the relative order of d_5, d_0, d_1)."""
import sys, json, hashlib, itertools, time, warnings
warnings.filterwarnings("ignore")
from multiprocessing import Pool
import gram_ref as GR, mpsolve

R = int(sys.argv[1]) if len(sys.argv) > 1 else 2

def sysid(order):
    G = GR.Grammar(GR.default_spec(R, order))
    var, rules = G.build()
    inv = {v: k for k, v in var.items()}
    def key(v):
        i, o = inv[v]; return (G.tlist[i], o)
    canon = sorted((key(v), sorted(tuple(key(j) for j in term) for term in rr)) for v, rr in enumerate(rules))
    return order, hashlib.sha256(repr(canon).encode()).hexdigest()[:16], len(G.tlist), len(var), sum(map(len, rules))

def crit(order):
    G = GR.Grammar(GR.default_spec(R, order))
    var, rules = G.build()
    S = mpsolve.System(rules, maxk=max(len(x) for rr in rules for x in rr))
    lo, hi, _ = S.critical()
    return order, 1 / lo, len(G.tlist), len(var), sum(map(len, rules))

if __name__ == "__main__":
    t0 = time.time()
    perms = list(itertools.permutations(range(6)))
    with Pool(4) as p:
        ids = p.map(sysid, perms)
    classes = {}
    for order, h, nt, nv, nterm in ids:
        classes.setdefault(h, []).append(order)
    print(f"R={R}: {len(perms)} orders -> {len(classes)} distinct systems ({time.time()-t0:.0f}s)")
    reps = [v[0] for v in classes.values()]
    with Pool(4) as p:
        res = p.map(crit, reps)
    res.sort(key=lambda r: r[1])
    for (order, g, nt, nv, nterm) in res:
        h = [k for k, v in classes.items() if order in v][0]
        rel = [k for k in order if k in (5, 0, 1)]
        print(f"rel.order(d5,d0,d1 subseq)={rel} rep={list(order)} class_size={len(classes[h])} types={nt} vars={nv} terms={nterm} growth={g:.10f}")
    print(f"total {time.time()-t0:.0f}s")
