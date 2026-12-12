"""Second, independent certificate check for (3,4,6,4) substitution bounds (Claude, 2026-12-07).
Shares only the region geometry and exact unit laws (l3464.py) with the main pipeline; the
gluing DP, the NC(n) poset, the weights and the certificate verification are written here
from scratch, in exact integer arithmetic.  Max-flow: the lab's closure_flow.c (Picard), whose
answer is re-verified here exactly (flow >= 0 on covers, in - out <= W_x for x != bottom).

Certificate lemma (JOURNAL Entry 4): if integers W_x <= 2^K w_x and a nonnegative flow f on
cover arcs (finer -> coarser) satisfy in(x) - out(x) <= W_x for all x != bottom, then
sum_U w >= 0 for every up-set U of NC(n) (U != whole poset: contains no bottom; whole poset:
sum w = 0 exactly).  w = Q - P (lower: lattice <=_st reference) or P - Q (upper).

Usage: python3 x3464_exact.py REGION KIND p t s y r       (graph-family side: t, s, y, r)
       python3 x3464_exact.py REGION KIND p q:qsep,qaa,q1,q2,qall   (general side law)
All numbers are exact decimals or fractions.
"""
import sys, os, struct, subprocess, time
from fractions import Fraction as F
from math import lcm
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from l3464 import lat_unit_law, ref_unit_law, generator_crit, unit_terminals
from r3464 import Region3464

REGIONS = {"R1": ([(0, 0)], ((1, 0), (0, 1))),
           "R3": ([(0, 0), (1, 0), (0, 1)], ((1, 1), (2, -1))),
           "R4rh": ([(0, 0), (1, 0), (0, 1), (1, 1)], ((-5, -2), (-3, -2)))}

def canon(lbl):
    m, out = {}, []
    for x in lbl:
        if x not in m: m[x] = len(m)
        out.append(m[x])
    return tuple(out)

def glue(units, bnd):
    """units: list of (terminal ids, {rgs: Fraction}).  Returns law over partitions of bnd
    (as canonical label tuples in bnd order)."""
    last = {}
    for k, (tl, _) in enumerate(units):
        for v in tl: last[v] = k
    bset = set(bnd)
    live, law = [], {(): 1}
    DEN = 1
    for k, (tl, ul0) in enumerate(units):
        d = 1
        for v in ul0.values(): d = lcm(d, v.denominator)
        ul = {key: v.numerator * (d // v.denominator) for key, v in ul0.items()}
        DEN *= d
        cmb = live + [v for v in tl if v not in live]
        keep = [v for v in cmb if v in bset or last[v] > k]
        pos = {v: i for i, v in enumerate(cmb)}
        new = {}
        items = list(ul.items())
        for st, w in law.items():
            for part, q in items:
                par = list(range(len(cmb)))
                def f(x):
                    while par[x] != x: par[x] = par[par[x]]; x = par[x]
                    return x
                first = {}
                for i, l in enumerate(st):
                    if l in first: par[f(i)] = f(first[l])
                    else: first[l] = i
                first = {}
                for l, v in zip(part, tl):
                    i = pos[v]
                    if l in first: par[f(i)] = f(first[l])
                    else: first[l] = i
                key = canon([f(pos[v]) for v in keep])
                new[key] = new.get(key, 0) + w * q
        live, law = keep, new
    assert sorted(live) == sorted(bnd)
    perm = [live.index(v) for v in bnd]
    out = {}
    for st, w in law.items():
        key = canon([st[i] for i in perm]); out[key] = out.get(key, 0) + w
    return {k: F(v, DEN) for k, v in out.items()}

def is_nc(lbl):
    n = len(lbl)
    for a in range(n):
        for b in range(a + 1, n):
            for c in range(b + 1, n):
                if lbl[c] != lbl[a] or lbl[b] == lbl[a]: continue
                for d in range(c + 1, n):
                    if lbl[d] == lbl[b]: return False
    return True

def nc_list(n):
    """All non-crossing partitions of [n] as canonical label tuples (recursive: block of 0)."""
    from functools import lru_cache
    @lru_cache(None)
    def gen(lo, hi):   # NC partitions of the interval [lo, hi) as lists of blocks
        if lo >= hi: return [[]]
        res = []
        rest = list(range(lo + 1, hi))
        # block containing lo: lo = b0 < b1 < ... ; gaps between are independent intervals
        def rec(cur, start, blocks_acc):
            # option: close block here; the interval [start, hi) is free
            for tail in gen(start, hi):
                res.append(blocks_acc + [tuple(cur)] + tail)
            for nxt in range(start, hi):
                for mid in gen(start, nxt):
                    rec(cur + [nxt], nxt + 1, blocks_acc + mid)
        rec([lo], lo + 1, [])
        return res
    out = []
    for blocks in gen(0, n):
        lbl = [0] * n
        for bi, b in enumerate(blocks):
            for x in b: lbl[x] = bi
        out.append(canon(lbl))
    return out

def catalan(n):
    from math import comb
    return comb(2 * n, n) // (n + 1)

def main():
    reg, kind = sys.argv[1], sys.argv[2]
    p = F(sys.argv[3])
    if sys.argv[4].startswith("q:"):
        from g3464 import crit_q_exact, ref_unit_law_q
        q = [F(v) for v in sys.argv[4][2:].split(",")]
        assert len(q) == 5 and min(q) >= 0 and sum(q) == 1
        crit_fn = lambda: crit_q_exact(q); ref_fn = lambda z: ref_unit_law_q(z, q)
    else:
        t, s, y, r = (F(x) for x in sys.argv[4:8])
        crit_fn = lambda: generator_crit(t, s, y, r); ref_fn = lambda z: ref_unit_law(z, t, s, y, r)
    K = 58
    t0 = time.time()
    cr = crit_fn()
    assert (cr < 0) if kind == "lower" else (cr > 0), ("reference status wrong", float(cr))
    print(f"generator crit = {float(cr):.6e} ({'sub' if cr < 0 else 'super'}critical)")
    R = Region3464(*REGIONS[reg])
    n = len(R.boundary)
    units = []
    for z in R.zs:
        P, Q = lat_unit_law(z, p), ref_fn(z)
        assert sum(P.values()) == 1 and sum(Q.values()) == 1
        units.append((unit_terminals(z), P, Q))
    LP = glue([(tl, P) for tl, P, Q in units], R.boundary)
    LQ = glue([(tl, Q) for tl, P, Q in units], R.boundary)
    assert sum(LP.values()) == 1 and sum(LQ.values()) == 1
    print(f"n = {n}, realised: lattice {len(LP)}, reference {len(LQ)}  ({time.time()-t0:.0f}s)")
    NC = nc_list(n)
    assert len(NC) == len(set(NC)) == catalan(n)
    idx = {x: i for i, x in enumerate(NC)}
    for k in list(LP) + list(LQ):
        assert k in idx, "realised partition is crossing"
    # covers: merge two blocks, result non-crossing
    lo, hi = [], []
    for i, x in enumerate(NC):
        nb = max(x) + 1
        for a in range(nb):
            for b in range(a + 1, nb):
                yv = canon([a if l == b else l for l in x])
                j = idx.get(yv)
                if j is not None: lo.append(i); hi.append(j)
    from math import comb
    assert len(lo) == comb(2 * n, n - 2), (len(lo), comb(2 * n, n - 2))
    bottom = idx[tuple(range(n))]
    W = []
    for x in NC:
        w = (LQ.get(x, 0) - LP.get(x, 0)) if kind == "lower" else (LP.get(x, 0) - LQ.get(x, 0))
        v = w * 2**K
        W.append(v.numerator // v.denominator)    # floor
    BIG = 1 << 62
    W[bottom] = BIG // 4     # bottom excluded (unconstrained)
    print(f"poset: {len(NC)} partitions, {len(lo)} covers ({time.time()-t0:.0f}s)")
    with open("/tmp/w/xg.bin", "wb") as f:
        f.write(struct.pack("<qq", len(NC), len(lo)))
        f.write(struct.pack(f"<{len(lo)}i", *lo)); f.write(struct.pack(f"<{len(hi)}i", *hi))
    with open("/tmp/w/xw.bin", "wb") as f:
        f.write(struct.pack(f"<{len(W)}q", *W))
    subprocess.run(["/tmp/closure_flow", "/tmp/w/xg.bin", "/tmp/w/xw.bin", "/tmp/w/xo.bin"], check=True, capture_output=True)
    data = open("/tmp/w/xo.bin", "rb").read()
    mf, ps = struct.unpack_from("<qq", data, 0)
    flow = struct.unpack_from(f"<{len(lo)}q", data, 16)
    # exact re-verification of the certificate
    bal = [0] * len(NC)
    for k in range(len(lo)):
        assert flow[k] >= 0
        bal[hi[k]] += flow[k]; bal[lo[k]] -= flow[k]
    bad = [i for i in range(len(NC)) if i != bottom and bal[i] > W[i]]
    ok = not bad
    print(f"max-flow {mf} of {ps}; violations {len(bad)} ({time.time()-t0:.0f}s)")
    print("RESULT:", "VERIFIED" if ok else "NOT VERIFIED", reg, kind, sys.argv[3:])

if __name__ == "__main__":
    main()
