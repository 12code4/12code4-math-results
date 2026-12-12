"""indep4 (2026-12) common tools: exact partition laws, modular glue driver, CRT,
NC(n) poset, Strassen certificate by integer max-flow with independent re-check.

Written from the definitions for the independent re-check; imports nothing from the lab.
"""
import os, sys, time, subprocess, hashlib, resource, itertools, random
from fractions import Fraction as F
import numpy as np
import gmpy2
from sympy import prevprime

HERE = os.path.dirname(os.path.abspath(__file__))
GLUE = os.environ.get("INDEP4_GLUE", os.path.join(HERE, "glue"))
NCFLOW = os.environ.get("INDEP4_NCFLOW", os.path.join(HERE, "ncflow"))
WORK = os.environ.get("INDEP4_WORK", "/tmp/indep4_work")
os.makedirs(WORK, exist_ok=True)
K = 59  # scale of the integer weights W = floor(2^K w)


def log(*a):
    print(*a, flush=True)


# ---------------------------------------------------------------- partitions
def canon(labels):
    """canonical RGS of a labelling"""
    ren = {}
    out = []
    for l in labels:
        if l not in ren:
            ren[l] = len(ren)
        out.append(ren[l])
    return tuple(out)


class UF:
    def __init__(self, n):
        self.p = list(range(n))

    def f(self, a):
        while self.p[a] != a:
            self.p[a] = self.p[self.p[a]]
            a = self.p[a]
        return a

    def u(self, a, b):
        a, b = self.f(a), self.f(b)
        if a != b:
            self.p[max(a, b)] = min(a, b)


def is_noncrossing(rgs):
    n = len(rgs)
    for a in range(n):
        for b in range(a + 1, n):
            for c in range(b + 1, n):
                if rgs[c] != rgs[a] or rgs[b] == rgs[a]:
                    continue
                for d in range(c + 1, n):
                    if rgs[d] == rgs[b]:
                        return False
    return True


def bond_law(vertices, edges, terminals):
    """Exact law of the partition of `terminals` induced by open edges.
    edges: list of (u, v, prob Fraction).  Brute force over all 2^|E| states."""
    idx = {v: i for i, v in enumerate(vertices)}
    law = {}
    E = len(edges)
    for mask in range(1 << E):
        w = F(1)
        uf = UF(len(vertices))
        for e, (a, b, pr) in enumerate(edges):
            if mask >> e & 1:
                w *= pr
                uf.u(idx[a], idx[b])
            else:
                w *= 1 - pr
        if w == 0:
            continue
        key = canon([uf.f(idx[t]) for t in terminals])
        law[key] = law.get(key, 0) + w
    assert sum(law.values()) == 1
    return law


def compose_law(parts, terminals):
    """Law of the partition of `terminals` induced by independent random partitions.
    parts: list of (verts_tuple, {rgs: prob}).  Exact, by enumeration."""
    allv = sorted({v for vs, _ in parts for v in vs} | set(terminals), key=repr)
    idx = {v: i for i, v in enumerate(allv)}
    law = {}
    items = [list(l.items()) for _, l in parts]
    for combo in itertools.product(*items):
        w = F(1)
        uf = UF(len(allv))
        for (vs, _), (rgs, pr) in zip(parts, combo):
            w *= pr
            first = {}
            for v, b in zip(vs, rgs):
                if b in first:
                    uf.u(idx[first[b]], idx[v])
                else:
                    first[b] = v
        if w == 0:
            continue
        key = canon([uf.f(idx[t]) for t in terminals])
        law[key] = law.get(key, 0) + w
    assert sum(law.values()) == 1
    return law


def law_denominator(law):
    d = 1
    for pr in law.values():
        d = d * pr.denominator // gmpy2.gcd(d, pr.denominator)
    return int(d)


# ---------------------------------------------------------------- primes
_PR = []


def primes_for(bits):
    global _PR
    need = bits // 61 + 2
    while len(_PR) < need:
        _PR.append(int(prevprime(_PR[-1] if _PR else (1 << 62) - 1)))
    return _PR[:need]


# ---------------------------------------------------------------- region law via glue
class Region:
    """vertex ids, boundary in cyclic order, cells = list of (terminals tuple, law)"""

    def __init__(self, boundary, cells, name=""):
        self.boundary = list(boundary)
        self.cells = cells
        self.name = name


def region_residues(reg, tag, primes):
    """Run the DP modulo the given primes only; returns {packed rgs: Garner digits} (no CRT;
    used to compare two decompositions / orders of the same region)."""
    global _RESIDUES_ONLY
    _RESIDUES_ONLY = True
    try:
        return region_law(reg, tag, primes)
    finally:
        _RESIDUES_ONLY = False


_RESIDUES_ONLY = False


def region_law(reg, tag, primes=None):
    """Exact law: returns (dict packed_rgs -> numerator (gmpy2 mpz), D)."""
    verts = {}
    for t in reg.boundary:
        verts.setdefault(t, len(verts))
    for ts, _ in reg.cells:
        for t in ts:
            verts.setdefault(t, len(verts))
    types = {}
    tlist = []
    D = 1
    for ts, law in reg.cells:
        key = (len(ts), tuple(sorted(law.items())))
        if key not in types:
            types[key] = len(tlist)
            d = law_denominator(law)
            tlist.append((len(ts), [(r, int(pr * d)) for r, pr in sorted(law.items())], d))
        D *= tlist[types[key]][2]
    if primes is None:
        primes = primes_for(int(gmpy2.mpz(D).bit_length()) + 2)
    M = 1
    for q in primes:
        M *= q
    assert M > D or _RESIDUES_ONLY
    fn = os.path.join(WORK, tag + ".in")
    with open(fn, "w") as f:
        f.write("%d %s\n" % (len(primes), " ".join(map(str, primes))))
        f.write("%d\n" % len(verts))
        f.write("%d %s\n" % (len(reg.boundary), " ".join(str(verts[b]) for b in reg.boundary)))
        f.write("%d\n" % len(tlist))
        for k, outs, d in tlist:
            f.write("%d %d\n" % (k, len(outs)))
            for r, num in outs:
                f.write(" ".join(map(str, r)) + " " + " ".join(str(num % q) for q in primes) + "\n")
        f.write("%d\n" % len(reg.cells))
        for ts, law in reg.cells:
            key = (len(ts), tuple(sorted(law.items())))
            f.write("%d %d %s\n" % (types[key], len(ts), " ".join(str(verts[t]) for t in ts)))
    out = os.path.join(WORK, tag + ".bin")
    t0 = time.time()
    r = subprocess.run([GLUE, fn, out], capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError("glue failed: " + r.stderr[-2000:])
    stages = [l for l in r.stderr.splitlines() if l.startswith("cell")]
    tail = r.stderr.splitlines()[-1]
    raw = np.fromfile(out, dtype=np.uint64)
    ns, nb, npr = int(raw[0]), int(raw[1]), int(raw[2])
    rec = raw[3:].reshape(ns, 1 + npr)
    if _RESIDUES_ONLY:
        os.remove(out)
        return {int(r[0]): tuple(int(x) for x in r[1:]) for r in rec}
    mods = [gmpy2.mpz(q) for q in primes]
    law = {}
    tot = gmpy2.mpz(0)
    for row in rec:
        dig = [gmpy2.mpz(int(x)) for x in row[1:]]
        N = dig[-1]
        for i in range(npr - 2, -1, -1):
            N = N * mods[i] + dig[i]
        assert 0 <= N <= D
        if N:
            law[int(row[0])] = N
        tot += N
    assert tot == D, "numerators do not sum to the denominator"
    os.remove(out)
    return law, D, dict(glue_seconds=time.time() - t0, states=ns, stage_info=tail,
                        peak_states=max(int(l.split(":")[1].split()[0]) for l in stages) if stages else ns)


def unpack(pk, n):
    return tuple((pk >> (4 * i)) & 15 for i in range(n))


def pack(rgs):
    v = 0
    for i, x in enumerate(rgs):
        v |= x << (4 * i)
    return v


# ---------------------------------------------------------------- NC poset
_POSET = {}


def nc_poset(n):
    if n in _POSET:
        return _POSET[n]
    nf = os.path.join(WORK, "nc%d_nodes.bin" % n)
    af = os.path.join(WORK, "nc%d_arcs.bin" % n)
    if not (os.path.exists(nf) and os.path.exists(af)):
        r = subprocess.run([NCFLOW, "poset", str(n), nf, af], capture_output=True, text=True)
        assert r.returncode == 0, r.stderr
    nodes = np.fromfile(nf, dtype=np.uint64)
    arcs = np.fromfile(af, dtype=np.uint32).reshape(-1, 2)
    from math import comb
    cat = comb(2 * n, n) // (n + 1)
    assert len(nodes) == cat, (len(nodes), cat)
    assert len(arcs) == comb(2 * n, n - 2), (len(arcs), comb(2 * n, n - 2))
    index = {int(x): i for i, x in enumerate(nodes)}
    bottom = index[pack(tuple(range(n)))] if n <= 16 else None
    _POSET[n] = (nodes, arcs, index, bottom, nf, af)
    return _POSET[n]


def check_arcs_refine(nodes, arcs, n, sel=None):
    """vectorised: every arc goes finer -> coarser (u refines v, u != v)."""
    A = arcs if sel is None else arcs[sel]
    CH = 2_000_000
    for s in range(0, len(A), CH):
        a = A[s:s + CH]
        U = nodes[a[:, 0]]
        V = nodes[a[:, 1]]
        lu = [(U >> np.uint64(4 * i)) & np.uint64(15) for i in range(n)]
        lv = [(V >> np.uint64(4 * i)) & np.uint64(15) for i in range(n)]
        ok = np.ones(len(a), bool)
        for i in range(n):
            for j in range(i + 1, n):
                ok &= ~((lu[i] == lu[j]) & (lv[i] != lv[j]))
        assert ok.all(), "arc not finer->coarser"
        assert (U != V).all()
    return True


def dominance(Pl, DP, Ql, DQ, n, side, tag):
    """side 'lower': need P <=_st Q (w = Q - P);  'upper': P >=_st Q (w = P - Q).
    Returns dict with verdict, flow numbers, exact deficit of the min-cut up-set."""
    nodes, arcs, index, bottom, nf, af = nc_poset(n)
    t0 = time.time()
    for pk in list(Pl) + list(Ql):
        assert pk in index, "support partition not in NC(n) (crossing?)"
    sgn = 1 if side == "lower" else -1
    num = {}
    DD = gmpy2.mpz(DP) * DQ
    W = np.zeros(len(nodes), dtype=np.int64)
    scale = gmpy2.mpz(1) << K
    keys = set(Pl) | set(Ql)
    for pk in keys:
        x = gmpy2.mpz(Ql.get(pk, 0)) * DP - gmpy2.mpz(Pl.get(pk, 0)) * DQ  # (Q-P)*DD
        x *= sgn
        num[pk] = x
        Wx = (x * scale) // DD  # floor
        W[index[pk]] = int(Wx)
    assert sum(num.values()) == 0  # both are probability laws
    Wf = os.path.join(WORK, tag + "_W.bin")
    W.tofile(Wf)
    ff = os.path.join(WORK, tag + "_flow.bin")
    cf = os.path.join(WORK, tag + "_cut.bin")
    r = subprocess.run([NCFLOW, "flow", nf, af, Wf, str(bottom), ff, cf], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    line = r.stdout.strip()
    demand = int(line.split("demand=")[1].split()[0])
    mf = int(line.split("maxflow=")[1].split()[0])
    feasible = (demand == mf)
    res = dict(flow_line=line, demand=demand, maxflow=mf, feasible=feasible,
               W_sha=hashlib.sha256(W.tobytes()).hexdigest()[:16], n_support=len(keys))
    fl = np.fromfile(ff, dtype=np.int64)
    if feasible:
        # ---- independent integer re-check of the flow certificate
        assert (fl >= 0).all()
        tot = sum(int(c.astype(object).sum()) for c in np.array_split(fl, max(1, len(fl) // 1000000)))
        assert tot < (1 << 62), "overflow guard"
        assert (fl[arcs[:, 0] == bottom] == 0).all()
        used = fl > 0
        check_arcs_refine(nodes, arcs, n, sel=used)
        net = np.zeros(len(nodes), dtype=np.int64)
        np.add.at(net, arcs[used, 1].astype(np.int64), fl[used])
        np.subtract.at(net, arcs[used, 0].astype(np.int64), fl[used])
        mask = np.ones(len(nodes), bool)
        mask[bottom] = False
        viol = int(((net > W) & mask).sum())
        res["recheck_violations"] = viol
        res["flow_total"] = tot
        res["flow_sha"] = hashlib.sha256(fl.tobytes()).hexdigest()[:16]
        res["verified"] = (viol == 0)
        # also: total W over non-bottom nodes vs demand (diagnostic only)
    else:
        cut = np.fromfile(cf, dtype=np.uint8).astype(bool)
        cut[bottom] = False
        # the source side of a min cut is an up-set (infinite upward arcs): check
        a = arcs[arcs[:, 0] != bottom]
        assert not (cut[a[:, 0]] & ~cut[a[:, 1]]).any(), "cut is not an up-set"
        sW = int(W[cut].sum())
        ex = gmpy2.mpz(0)
        cutidx = set(np.nonzero(cut)[0].tolist())
        for pk, x in num.items():
            if index[pk] in cutidx:
                ex += x
        res["cut_size"] = int(cut.sum())
        res["cut_sum_W"] = sW
        res["cut_exact_deficit"] = F(int(ex), int(DD))  # sum_U w, exact
        res["verified"] = False
    for fn in (Wf, ff, cf):
        os.remove(fn)
    res["flow_seconds"] = time.time() - t0
    return res


def bruteforce_upsets(P, Q, n):
    """min over ALL up-sets U of NC(n) of sum_U (Q - P), exact, by depth-first enumeration of
    up-sets (elements decided coarsest first; x may be included only if all its covers are).
    Returns (min, number of up-sets)."""
    import sys
    sys.setrecursionlimit(10000)
    nodes, arcs, index, bottom, _, _ = nc_poset(n)
    N = len(nodes)
    succ = [[] for _ in range(N)]
    for a, b in arcs:
        succ[int(a)].append(int(b))
    order = sorted(range(N), key=lambda i: len(set(unpack(int(nodes[i]), n))))
    dens = 1
    for v in list(P.values()) + list(Q.values()):
        dens = dens * v.denominator // gmpy2.gcd(dens, v.denominator)
    d = [int((Q.get(int(x), 0) - P.get(int(x), 0)) * dens) for x in nodes]
    inc = [False] * N
    best = [None, 0]

    def rec(k, s):
        if k == N:
            best[1] += 1
            if best[0] is None or s < best[0]:
                best[0] = s
            return
        x = order[k]
        rec(k + 1, s)
        for j in succ[x]:
            if not inc[j]:
                return
        inc[x] = True
        rec(k + 1, s + d[x])
        inc[x] = False
    rec(0, 0)
    return F(best[0], int(dens)), best[1]


def peak_mem_gb():
    """(python process peak, largest child process peak) in GB (ru_maxrss)"""
    return (resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6,
            resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss / 1e6)


def sha_sources():
    out = {}
    for fn in sorted(os.listdir(HERE)):
        if fn.endswith((".py", ".c", ".md")):
            out[fn] = hashlib.sha256(open(os.path.join(HERE, fn), "rb").read()).hexdigest()
    return out
