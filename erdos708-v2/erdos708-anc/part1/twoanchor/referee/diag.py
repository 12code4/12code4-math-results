# Direct checks of (H3') and (HV') on concrete instances (A' after anchors, window I).
import random, sys, time, json
from itertools import combinations
from construct import *
import stress

def hall_slacks(A, X, pairmode="maxu", target=None, rng=None):
    A = sorted(set(A)); n = len(A); M = max(A)
    rng = rng or random.Random(0)
    cls = {a: classify(a, n, M, pairmode, target, rng) for a in A}
    anc = choose_anchors(A, cls, n, M, X, rng)
    z1, z2 = anc[1], anc[2]
    Ap = [a for a in A if a not in (z1, z2)]
    md = {}; w = {}; n3 = 0
    for a in Ap:
        k = cls[a]
        if k[0] == "3":
            n3 += 1; md[k[1]] = md.get(k[1], 0) + 1
            if is_medium(k[2], n, M): w[k[2]] = w.get(k[2], 0) + 1
        elif k[0] == "2":
            for v in k[1]:
                if is_medium(v, n, M): w[v] = w.get(v, 0) + 1
        else:
            if k[2] >= 2 and is_medium(k[2], n, M): w[k[2]] = w.get(k[2], 0) + 1
    C = {}
    def Cs(v):
        if v not in C: C[v] = set(mults(v, X, M))
        return C[v]
    h3 = None
    ds = list(md)
    if len(ds) <= 14:
        for r in range(1, len(ds) + 1):
            for T in combinations(ds, r):
                S = set().union(*(Cs(d) for d in T))
                s = len(S) - sum(md[d] for d in T)
                if h3 is None or s < h3: h3 = s
    hv = None
    vs = list(w)
    for r in (1, 2, 3):
        if r == 3 and len(vs) > 45: break
        for V in combinations(vs, r):
            S = set().union(*(Cs(v) for v in V))
            s = len(S) - sum(w[v] for v in V) - n3
            if hv is None or s < hv: hv = s
    return h3, hv, len(ds), len(vs)

if __name__ == "__main__":
    seed = int(sys.argv[1]); budget = float(sys.argv[2])
    rng = random.Random(seed); t0 = time.time()
    worst = {}; cnt = {}; bad = []
    fams = ["c3", "c3", "c3", "squares", "dominant", "top", "random", "divpoint"]
    while time.time() - t0 < budget:
        fam = rng.choice(fams)
        A, info = stress.FAMS[fam](rng)
        M = max(A)
        for X in stress.windows(A, info, rng, M)[:4]:
            pm = info.get("pairmode", "maxu")
            h3, hv, nd, nv = hall_slacks(A, X, pm, info.get("target"), random.Random(rng.random()))
            cnt[fam] = cnt.get(fam, 0) + 1
            wv = worst.setdefault(fam, [None, None])
            if h3 is not None and (wv[0] is None or h3 < wv[0]): wv[0] = h3
            if hv is not None and (wv[1] is None or hv < wv[1]): wv[1] = hv
            if (h3 is not None and h3 < 2) or (hv is not None and hv < 2):
                bad.append((fam, A, X, h3, hv))
    print("counts", cnt); print("min slack (H3' needs >=2, HV' needs >=2):", worst)
    for b in bad[:10]: print("BAD", b)
    print("bad", len(bad))
