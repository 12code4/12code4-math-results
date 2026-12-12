"""Check that the C builder (wgram.c) gives exactly the same expanded Y-only system as
the Python reference builder (gram_ref.py) for a given spec: same variables (keyed by
entry state, exit region, exit state as cell sets) and the same multiset of monomials."""
import sys, json, warnings
warnings.filterwarnings("ignore")
from collections import Counter
import gram_ref as GR, wgram as WGm

def cellset(mask, W):
    return frozenset(tuple(W[i]) for i in range(len(W)) if int(mask) >> i & 1)

def compare(spec):
    W = [tuple(c) for c in spec["window"]]
    G = GR.Grammar(spec); var, rules = G.build()
    inv = {v: k for k, v in var.items()}
    def k1(v):
        i, o = inv[v]; t = G.tlist[i]
        return (t[0] == 'root', cellset(t[1], G.W), cellset(t[2], G.W), cellset(o, G.W))
    A = {k1(v): Counter(tuple(sorted(k1(j) for j in term)) for term in rr) for v, rr in enumerate(rules)}
    C = WGm.WG(spec, verbose=False)
    S, xi, o, tid, xl = C.ykeys()
    qst, qty, qtq, yst, ytq, qlev = C.export()
    def k2(v):
        return (int(xi[v]) == 0, cellset(S[v], W), cellset(xl[xi[v]], W), cellset(o[v], W))
    keys = [k2(v) for v in range(C.NY)]
    qm = [None] * C.NQ
    for q in range(C.NQ):   # level order => dependencies first
        ms = []
        for i in range(qst[q], qst[q + 1]):
            a, b = keys[qty[i]], qtq[i]
            if b < 0: ms.append((a,))
            else: ms.extend((a,) + m for m in qm[b])
        qm[q] = ms
    B = {}
    for v in range(C.NY):
        cnt = Counter()
        for i in range(yst[v], yst[v + 1]):
            b = ytq[i]
            if b < 0: cnt[()] += 1
            else:
                for m in qm[b]: cnt[tuple(sorted(m))] += 1
        B[keys[v]] = cnt
    ok = A == B
    return ok, len(G.tlist), len(var), sum(map(len, rules)), C.NT, C.NY, C.NQ, C.NQT

if __name__ == "__main__":
    spec = json.load(open(sys.argv[1]))
    print(compare(spec))
