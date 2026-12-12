"""Referee's own type system for the N-grammar (written from the rule, not from fast_n.py).

Directions: index i <-> axis i//2, sign + iff i even (+e1,-e1,+e2,-e2,...), the BFS order.
Type of a node u: (K, A) with K = bitmask of u's child directions and, for each z in K (ascending),
A_z = bitmask of directions allowed for the children of u+z.
Phi(K,A) = sum over S_z subset A_z (z in K) of prod_z Psi(type of u+z).
Type of u+z = (S_z, (B_w)_{w in S_z}), B_w = directions t with u+z+w+t outside N[P(u+z+w)],
P(u+z+w) = {u, u+z} + {u+k : k in K} + {u+z+w' : w' in S_z, w' < w}
          + {u+z'+z : z' in K, z' < z, z in S_{z'}}            (N-rule, v=u, parent u+z)
DP over children of u in ascending order; DP state = frozenset of literal pairs (z', t):
earlier child z' has a child in direction t, kept only for t a LATER child direction of u.
No cell-level merging, no reuse of the lead's geometry code.
"""
import itertools


def dirs(d):
    out = []
    for a in range(d):
        for s in (1, -1):
            v = [0] * d; v[a] = s; out.append(tuple(v))
    return out


def vadd(a, b):
    return tuple(p + q for p, q in zip(a, b))


def l1(a, b):
    return sum(abs(p - q) for p, q in zip(a, b))


def blist(m):
    return [i for i in range(m.bit_length()) if m >> i & 1]


def submasks(m):
    s = m
    while True:
        yield s
        if s == 0:
            return
        s = (s - 1) & m


class RefN:
    def __init__(self, d):
        self.d = d
        self.D = dirs(d)
        self.nd = 2 * d
        self.O = tuple([0] * d)
        self.ctcache = {}

    def allowed_children(self, xcell, P):
        """bitmask of t with xcell+D[t] not in N[P] (closed L1-neighbourhood)."""
        m = 0
        for t in range(self.nd):
            y = vadd(xcell, self.D[t])
            if all(l1(y, p) >= 2 for p in P):
                m |= 1 << t
        return m

    def root_types(self):
        res = []
        for K in range(1 << self.nd):
            Ks = blist(K)
            A = []
            for f in Ks:
                P = [self.O] + [self.D[h] for h in Ks if h < f]
                A.append(self.allowed_children(self.D[f], P))
            res.append((K, tuple(A)))
        return res

    def child_type(self, K, z, S, cousins_from):
        """cousins_from: tuple of earlier child directions z' of u having a child in direction z."""
        key = (K, z, S, cousins_from)
        r = self.ctcache.get(key)
        if r is not None:
            return r
        D = self.D
        base = [self.O, D[z]] + [D[k] for k in blist(K)] + [vadd(D[zp], D[z]) for zp in cousins_from]
        B = []
        earlier = []
        for w in blist(S):
            x = vadd(D[z], D[w])
            B.append(self.allowed_children(x, base + earlier))
            earlier.append(x)
        r = (S, tuple(B))
        self.ctcache[key] = r
        return r

    def dag(self, K, A):
        """Return list of stages; each stage a list of (src_state, dst_state, child_type)
        plus final states. States are frozensets of (z', t) pairs."""
        Ks = blist(K)
        stages = []
        states = {frozenset()}
        for j, z in enumerate(Ks):
            later = set(Ks[j + 1:])
            st = []
            new = set()
            for C in states:
                cf = tuple(sorted(zp for (zp, t) in C if t == z))
                for S in submasks(A[j]):
                    ct = self.child_type(K, z, S, cf)
                    Cn = frozenset([(zp, t) for (zp, t) in C if t in later] + [(z, t) for t in blist(S) if t in later])
                    st.append((C, Cn, ct))
                    new.add(Cn)
            stages.append(st)
            states = new
        return stages, states


def closure(R):
    roots = R.root_types()
    idx = {}
    order = []
    dags = []
    todo = list(roots)
    for t in roots:
        if t not in idx:
            idx[t] = len(order); order.append(t)
    i = 0
    while i < len(order):
        K, A = order[i]
        stages, finals = R.dag(K, A)
        dags.append((stages, finals))
        for st in stages:
            for _, _, ct in st:
                if ct not in idx:
                    idx[ct] = len(order); order.append(ct)
        i += 1
    return roots, order, idx, dags


def build_flat(R, verbose=False):
    """Closure from the root types with a flat slot DAG (own construction).
    Returns dict: order (types), idx, roots, start[type], stages[j] = (src, dst, ch) python lists,
    finals = list of (slot, type), depth[type] = |K|."""
    import time
    t0 = time.time()
    roots = R.root_types()
    idx, order = {}, []
    for t in roots:
        if t not in idx:
            idx[t] = len(order); order.append(t)
    nslot = 0
    start = []
    stages = [([], [], []) for _ in range(R.nd)]
    finals = []
    i = 0
    while i < len(order):
        K, A = order[i]
        s0 = nslot; nslot += 1; start.append(s0)
        Ks = blist(K)
        states = {frozenset(): s0}
        for j, z in enumerate(Ks):
            later = set(Ks[j + 1:])
            src, dst, ch = stages[j]
            new = {}
            for C, sl in states.items():
                cf = tuple(sorted(zp for (zp, t) in C if t == z))
                keep = [(zp, t) for (zp, t) in C if t in later]
                for S in submasks(A[j]):
                    ct = R.child_type(K, z, S, cf)
                    ci = idx.get(ct)
                    if ci is None:
                        ci = idx[ct] = len(order); order.append(ct)
                    Cn = frozenset(keep + [(z, t) for t in blist(S) if t in later])
                    ds = new.get(Cn)
                    if ds is None:
                        ds = new[Cn] = nslot; nslot += 1
                    src.append(sl); dst.append(ds); ch.append(ci)
            states = new
        for sl in states.values():
            finals.append((sl, i))
        i += 1
        if verbose and i % 1000 == 0:
            print(f'  {i}/{len(order)} types, {nslot} slots, {time.time()-t0:.0f}s', flush=True)
    return dict(order=order, idx=idx, roots=roots, start=start, stages=stages, finals=finals,
                nslot=nslot, time=time.time() - t0)
