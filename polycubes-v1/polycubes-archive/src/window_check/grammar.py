"""Task 2: the window grammar as a finite multi-type recursion (independent implementation).

Type of a node u: (K, (A_z)_{z in K}) where K = u's own child-direction set and A_z = the
window-allowed direction set of the child u+z.  Everything the subtree of u needs is
determined by this pair, because the window of a grandchild u+z+w is
   P(u+z+w) = {u, u+z} u (u+K) u {children of earlier siblings u+z', z'<z} u {u+z+w' : w'<w, w' in K_z},
all of which lies in u's own family.  Recursion (exact, finite):
   Psi(K, A) = x * sum_{K_z subset A_z, z in K} prod_{z in K} Psi(K_z, (A'_{z,w})_{w in K_z}),
with A'_{z,w} computed from the cells above.  The sum is evaluated by a left-to-right DP over
the children of u whose state is the set C of grandchild cells (relative to u) laid down so far,
pruned to the cells that can still matter for later children.
Total GF of window-grammar trees = sum_{K_r subset D} Psi(K_r, A^root).
"""
import itertools
import sys
import time
import numpy as np
from common import dirs, add


class Geometry:
    def __init__(self, d):
        self.d = d
        self.D = dirs(d)
        nd = len(self.D)
        self.nd = nd
        origin = tuple([0] * d)
        cells = [origin] + list(self.D)
        n2 = sorted({add(a, b) for a in self.D for b in self.D} - {origin})
        cells += n2
        self.cells = cells
        self.cid = {c: i for i, c in enumerate(cells)}
        self.norm2_bits = 0
        for c in n2:
            self.norm2_bits |= 1 << self.cid[c]
        # block[(z,w,t)] = bitmask of universe cells equal or adjacent to z+w+t
        self.block = {}
        for z in range(nd):
            for w in range(nd):
                for t in range(nd):
                    y = add(add(self.D[z], self.D[w]), self.D[t])
                    m = 0
                    for c in [y] + [add(y, s) for s in self.D]:
                        if c in self.cid:
                            m |= 1 << self.cid[c]
                    self.block[(z, w, t)] = m
        self.bit_origin = 1 << self.cid[origin]
        self.bit_dir = [1 << self.cid[self.D[i]] for i in range(nd)]
        self.bit_zw = [[(1 << self.cid[add(self.D[z], self.D[w])]) if add(self.D[z], self.D[w]) != origin else 0
                        for w in range(nd)] for z in range(nd)]

    def allowed(self, z, w, Q):
        out = 0
        for t in range(self.nd):
            if not (self.block[(z, w, t)] & Q):
                out |= 1 << t
        return out

    def root_types(self):
        """Root: all 2d directions allowed. Child r+f has window {r} u {earlier children of r}."""
        nd = self.nd
        res = []
        for K in range(1 << nd):
            Ks = [i for i in range(nd) if K >> i & 1]
            A = []
            for f in Ks:
                P = [tuple([0] * self.d)] + [self.D[h] for h in Ks if h < f]
                blocked = set(P)
                for p in P:
                    for s in self.D:
                        blocked.add(add(p, s))
                a = 0
                for t in range(nd):
                    if add(self.D[f], self.D[t]) not in blocked:
                        a |= 1 << t
                A.append(a)
            res.append((K, tuple(A)))
        return res


def submasks(m):
    s = m
    out = []
    while True:
        out.append(s)
        if s == 0:
            break
        s = (s - 1) & m
    return out


def bits(m):
    i = 0
    out = []
    while m:
        if m & 1:
            out.append(i)
        m >>= 1
        i += 1
    return out


def build(d, verbose=True, max_types=None):
    G = Geometry(d)
    nd = G.nd
    t0 = time.time()
    roots = G.root_types()
    tid = {}
    types = []
    stack = []

    def get(t):
        i = tid.get(t)
        if i is None:
            i = len(types)
            tid[t] = i
            types.append(t)
            stack.append(i)
        return i

    root_ids = [get(t) for t in roots]
    # transitions: per stage j, lists of (src_slot, dst_slot, child_type)
    stages = [([], [], []) for _ in range(nd)]
    nslots = 0
    start_slot = {}   # type -> slot id of the empty initial state
    final_slots = []  # (slot, type)
    child_cache = {}
    while stack:
        ti = stack.pop()
        K, A = types[ti]
        Ks = bits(K)
        start = nslots
        nslots += 1
        start_slot[ti] = start
        if not Ks:
            final_slots.append((start, ti))
            continue
        Kbits = G.bit_origin
        for z in Ks:
            Kbits |= G.bit_dir[z]
        # relevance mask of C-cells for children at positions > j
        rel = [0] * (len(Ks) + 1)
        for j in range(len(Ks) - 1, -1, -1):
            z = Ks[j]
            m = 0
            for w in bits(A[j]):
                for t in range(nd):
                    m |= G.block[(z, w, t)]
            rel[j] = rel[j + 1] | (m & G.norm2_bits)
        states = {0: start}
        for j, z in enumerate(Ks):
            new = {}
            src_l, dst_l, ch_l = stages[j]
            for C, slot in states.items():
                for S in submasks(A[j]):
                    key = (Kbits, z, C, S)
                    r = child_cache.get(key)
                    if r is None:
                        Q = Kbits | C
                        Aw = []
                        for w in bits(S):
                            Aw.append(G.allowed(z, w, Q))
                            Q |= G.bit_zw[z][w]
                        r = ((S, tuple(Aw)), Q & G.norm2_bits)
                        child_cache[key] = r
                    ct, Cn = r
                    cid_ = get(ct)
                    Cn &= rel[j + 1]
                    ds = new.get(Cn)
                    if ds is None:
                        ds = nslots
                        nslots += 1
                        new[Cn] = ds
                    src_l.append(slot); dst_l.append(ds); ch_l.append(cid_)
            states = new
        for C, slot in states.items():
            final_slots.append((slot, ti))
        if verbose and len(types) % 20000 == 0:
            print(f"  types={len(types)} pending={len(stack)} slots={nslots} t={time.time()-t0:.0f}s", flush=True)
        if max_types and len(types) > max_types:
            raise RuntimeError("too many types")
    sys_ = {
        "d": d, "types": types, "root_ids": root_ids, "nslots": nslots,
        "start_slot": np.array([start_slot[i] for i in range(len(types))], dtype=np.int64),
        "stages": [tuple(np.array(a, dtype=np.int64) for a in st) for st in stages],
        "final_slot": np.array([s for s, _ in final_slots], dtype=np.int64),
        "final_type": np.array([t for _, t in final_slots], dtype=np.int64),
        "build_time": time.time() - t0,
    }
    if verbose:
        ntr = sum(len(st[0]) for st in sys_["stages"])
        print(f"d={d}: types={len(types)} slots={nslots} transitions={ntr} build={sys_['build_time']:.1f}s", flush=True)
    return sys_


def phi(sys_, U):
    """Phi(U)[type] = sum over children choices of product of U[child types] (floats)."""
    V = np.zeros(sys_["nslots"])
    V[sys_["start_slot"]] = 1.0
    for src, dst, ch in sys_["stages"]:
        if len(src):
            V += np.bincount(dst, weights=V[src] * U[ch], minlength=len(V))
    return np.bincount(sys_["final_type"], weights=V[sys_["final_slot"]], minlength=len(U))


def series(sys_, N):
    """Coefficients 1..N of the total window-grammar tree GF, via truncated power series."""
    T = len(sys_["types"])
    Psi = np.zeros((T, N + 1), dtype=object)
    Psi[:, :] = 0
    # iterate Psi = x*Phi(Psi) N times (each iteration fixes one more coefficient)
    for _ in range(N):
        V = np.zeros((sys_["nslots"], N + 1), dtype=object)
        V[:, :] = 0
        V[sys_["start_slot"], 0] = 1
        for src, dst, ch in sys_["stages"]:
            for s, dd, c in zip(src, dst, ch):
                a = V[s]; b = Psi[c]
                if not any(a) or not any(b):
                    continue
                prod = np.convolve(a, b)[:N + 1]
                V[dd] = V[dd] + prod
        Ph = np.zeros((T, N + 1), dtype=object); Ph[:, :] = 0
        for s, t in zip(sys_["final_slot"], sys_["final_type"]):
            Ph[t] = Ph[t] + V[s]
        new = np.zeros((T, N + 1), dtype=object); new[:, :] = 0
        new[:, 1:] = Ph[:, :N]
        Psi = new
    tot = sum(Psi[r] for r in sys_["root_ids"])
    return [int(c) for c in tot[1:]]


def direct_count(d, N):
    """Count window-grammar trees with n nodes (n<=N) by simulating the BFS process directly
    (cells, windows computed from the tree itself; no types). Independent of the recursion."""
    D = dirs(d)
    nd = len(D)
    counts = [0] * (N + 1)
    origin = tuple([0] * d)

    def allowed_for(k, pos, par, ch, order):
        x = order[k]
        w = par[x]
        if w is None:
            return list(range(nd))
        v = par[w]
        if v is None:
            P = [order[0]] + [c for c in ch[order[0]] if c < x]
        else:
            P = [v, w] + list(ch[v])
            for c in ch[v]:
                for g in ch.get(c, []):
                    if g < x:
                        P.append(g)
        blocked = set()
        for p in P:
            blocked.add(pos[p])
            for s in D:
                blocked.add(add(pos[p], s))
        return [i for i in range(nd) if add(pos[x], D[i]) not in blocked]

    # nodes identified by queue index
    def rec(k, pos, par, ch, n):
        if k == n:
            counts[n] += 1
            return
        al = allowed_for(k, pos, par, ch, list(range(n)))
        room = N - n
        for r in range(0, min(room, len(al)) + 1):
            for S in itertools.combinations(al, r):
                new_ids = list(range(n, n + r))
                for i, s in zip(new_ids, S):
                    pos[i] = add(pos[k], D[s]); par[i] = k; ch[i] = []
                ch[k] = new_ids
                rec(k + 1, pos, par, ch, n + r)
                for i in new_ids:
                    del pos[i]; del par[i]; del ch[i]
                ch[k] = []
        # counts only when queue exhausted
    rec(0, {0: origin}, {0: None}, {0: []}, 1)
    return counts[1:]


def growth(sys_, lo=0.0, hi=1.0, iters=60, inner=20000, tol=1e-13):
    """Bisection on x: x < x_c iff the iteration Psi <- x Phi(Psi) from 0 converges."""
    T = len(sys_["types"])

    def converges(x):
        U = np.zeros(T)
        for it in range(inner):
            Un = x * phi(sys_, U)
            if not np.all(np.isfinite(Un)) or Un.max() > 1e12:
                return False, None
            if np.max(np.abs(Un - U)) < tol * max(1.0, Un.max()):
                return True, Un
            U = Un
        return False, None

    best = None
    for _ in range(iters):
        mid = (lo + hi) / 2
        ok, U = converges(mid)
        if ok:
            lo, best = mid, U
        else:
            hi = mid
        if hi - lo < 1e-11:
            break
    return lo, hi, best


if __name__ == "__main__":
    d = int(sys.argv[1])
    S = build(d)
    if len(sys.argv) > 2 and sys.argv[2] == "series":
        N = int(sys.argv[3])
        t = time.time(); print("recursion series:", series(S, N), f"{time.time()-t:.1f}s")
        t = time.time(); print("direct count    :", direct_count(d, N), f"{time.time()-t:.1f}s")
