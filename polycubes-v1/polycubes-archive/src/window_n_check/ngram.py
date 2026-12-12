"""N-grammar type system, written from the spec only (independent checker).

Directions: index 2a = +e_a, 2a+1 = -e_a, a = 0..d-1.  Bitmask bit s <-> direction s.
A type (K, A): K = child-direction mask of a non-root node u, A = tuple of allowed
masks of its children, children in increasing direction index.

Child types of u (u at the origin, children c_i = e_{k_i}):
  grandchild x = c_i + e_t (t in K_i) has
  P(x) = {u, c_i} u (u+K) u {c_i+e_t' : t' in K_i, t' < t} u {e_{k_j}+e_{k_i} : j < i, k_i in K_j}
  allowed(x) = {s : x+e_s not in N[P(x)]}.
Phi is a left-to-right DP over the children of u.  DP state: for each later child i',
the extra blocked masks contributed by cousins e_{k_j}+e_{k_i'} (j already processed),
packed per grandchild direction t.  Merging by this "effect" is exact because
N[P u Q] = N[P] u N[Q] (blocked sets are unions).
"""
import itertools
from functools import lru_cache


class Geo:
    def __init__(self, d):
        self.d = d
        self.D = 2 * d
        self.FULL = (1 << self.D) - 1
        self.vec = []
        for s in range(self.D):
            v = [0] * d
            v[s // 2] = 1 if s % 2 == 0 else -1
            self.vec.append(tuple(v))

    def add(self, a, b):
        return tuple(p + q for p, q in zip(a, b))

    def nb(self, cells):
        out = set(cells)
        for c in cells:
            for v in self.vec:
                out.add(self.add(c, v))
        return out

    def blocked(self, x, Nset):
        m = 0
        for s, v in enumerate(self.vec):
            if self.add(x, v) in Nset:
                m |= 1 << s
        return m


def bits(m):
    out = []
    s = 0
    while m:
        if m & 1:
            out.append(s)
        m >>= 1
        s += 1
    return out


def submasks(m):
    """all submasks of m (including 0 and m)."""
    s = m
    out = []
    while True:
        out.append(s)
        if s == 0:
            break
        s = (s - 1) & m
    return out


class NGrammar:
    def __init__(self, d):
        self.g = Geo(d)
        self.d = d
        self.D = 2 * d
        self.FULL = self.g.FULL
        self.origin = tuple([0] * d)
        self._fam = {}
        self._ct = {}

    # ---- root -----------------------------------------------------------
    def root_type(self, Kr):
        g = self.g
        ks = bits(Kr)
        A = []
        for i, k in enumerate(ks):
            P = [self.origin] + [g.vec[k2] for k2 in ks[:i]]
            A.append(self.FULL & ~g.blocked(g.vec[k], g.nb(P)))
        return (Kr, tuple(A))

    def root_types(self):
        return [self.root_type(Kr) for Kr in range(1 << self.D)]

    # ---- family data for a type (depends on K and A) --------------------
    def family(self, T):
        """precomputed data for computing child types of T."""
        if T in self._fam:
            return self._fam[T]
        g = self.g
        K, A = T
        ks = bits(K)
        m = len(ks)
        base_cells = [self.origin] + [g.vec[k] for k in ks]
        per = []
        for i, k in enumerate(ks):
            c = g.vec[k]
            base0 = {}
            for t in bits(A[i]):
                x = g.add(c, g.vec[t])
                base0[t] = g.blocked(x, g.nb(base_cells))
            # cousin effect from earlier sibling j (if k in K_j): cell e_kj + e_k
            Eone = {}
            for j in range(i):
                if not (A[j] >> k) & 1:
                    continue
                q = g.add(g.vec[ks[j]], c)
                Nq = g.nb([q])
                E = 0
                for t in bits(A[i]):
                    x = g.add(c, g.vec[t])
                    E |= (g.blocked(x, Nq) & ~base0[t]) << (self.D * t)
                Eone[j] = E
            per.append(dict(k=k, c=c, base0=base0, Eone=Eone))
        fam = dict(ks=ks, m=m, base_cells=base_cells, per=per, A=A)
        self._fam[T] = fam
        return fam

    def child_type(self, T, i, Ki, E):
        """type of child i of T when it takes child set Ki and cousin effect E (packed)."""
        key = (T, i, Ki, E)
        r = self._ct.get(key)
        if r is not None:
            return r
        g = self.g
        fam = self.family(T)
        p = fam['per'][i]
        c = p['c']
        out = []
        earlier = []
        for t in bits(Ki):
            x = g.add(c, g.vec[t])
            cells = fam['base_cells'] + earlier
            # recompute directly from cells (base0 only used for E packing)
            bl = g.blocked(x, g.nb(cells)) | ((E >> (self.D * t)) & self.FULL)
            out.append(self.FULL & ~bl)
            earlier.append(x)
        r = (Ki, tuple(out))
        self._ct[key] = r
        return r

    def child_type_raw(self, T, i, Ki, M):
        """same, from the raw cousin set M (list of earlier sibling dirs), no packing."""
        g = self.g
        fam = self.family(T)
        k = fam['ks'][i]
        c = g.vec[k]
        cous = [g.add(g.vec[kj], c) for kj in M]
        out = []
        earlier = []
        for t in bits(Ki):
            x = g.add(c, g.vec[t])
            cells = fam['base_cells'] + earlier + cous
            out.append(self.FULL & ~g.blocked(x, g.nb(cells)))
            earlier.append(x)
        return (Ki, tuple(out))

    # ---- closure ----------------------------------------------------------
    def children_types_all(self, T):
        """all child types that can occur under T (raw enumeration of M)."""
        fam = self.family(T)
        ks, A = fam['ks'], fam['A']
        res = set()
        for i, k in enumerate(ks):
            avail = [ks[j] for j in range(i) if (A[j] >> k) & 1]
            for r in range(len(avail) + 1):
                for M in itertools.combinations(avail, r):
                    for Ki in submasks(A[i]):
                        res.add(self.child_type_raw(T, i, Ki, M))
        return res

    def closure(self, start):
        types = {}
        order = []
        stack = list(start)
        for T in start:
            if T not in types:
                types[T] = len(order)
                order.append(T)
        stack = list(order)
        while stack:
            T = stack.pop()
            for C in self.children_types_all(T):
                if C not in types:
                    types[C] = len(order)
                    order.append(C)
                    stack.append(C)
        return order, types

    # ---- DP DAG -----------------------------------------------------------
    def build_dag(self, order, index, strict=True):
        """DAG nodes: (type id, i, state).  Node 0 = terminal (value 1).
        Returns start[T], layers[r] = (src, dst, ct) lists, nnodes.
        If strict, a child type missing from index raises KeyError."""
        node_id = {('END',): 0}
        nlayer = {0: 0}
        edges = {}  # r -> (src, dst, ct)
        start = []
        missing = set()
        for tid, T in enumerate(order):
            fam = self.family(T)
            m = fam['m']
            ks, A, per = fam['ks'], fam['A'], fam['per']

            def nid(i, state):
                if i == m:
                    return 0
                key = (tid, i, state)
                v = node_id.get(key)
                if v is None:
                    v = len(node_id)
                    node_id[key] = v
                return v
            s0 = tuple([0] * m)
            start.append(nid(0, s0))
            frontier = {s0}
            for i in range(m):
                r = m - i
                L = edges.setdefault(r, ([], [], []))
                nxt = set()
                for st in frontier:
                    src = nid(i, st)
                    Ei = st[0]
                    rest = st[1:]
                    for Ki in submasks(A[i]):
                        ct = self.child_type(T, i, Ki, Ei)
                        cid = index.get(ct)
                        if cid is None:
                            if strict:
                                raise KeyError(ct)
                            missing.add(ct)
                            continue
                        new = tuple(rest[q] | (per[i + 1 + q]['Eone'][i] if (Ki >> ks[i + 1 + q]) & 1 else 0)
                                    for q in range(len(rest)))
                        dst = nid(i + 1, new)
                        L[0].append(src); L[1].append(dst); L[2].append(cid)
                        if i + 1 < m:
                            nxt.add(new)
                frontier = nxt
        return dict(start=start, layers=edges, nnodes=len(node_id), missing=missing)


# ---- evaluation ----------------------------------------------------------
def eval_float(dag, U, np):
    val = np.zeros(dag['nnodes'])
    val[0] = 1.0
    for r in sorted(dag['layers']):
        if r == 0:
            continue
        src, dst, ct = dag['np'][r]
        val += np.bincount(src, weights=U[ct] * val[dst], minlength=dag['nnodes'])
    return val[dag['start_np']]


def eval_float_jvp(dag, U, V, np):
    """returns Phi(U) and directional derivative D Phi(U)[V]."""
    val = np.zeros(dag['nnodes']); dv = np.zeros(dag['nnodes'])
    val[0] = 1.0
    for r in sorted(dag['layers']):
        if r == 0:
            continue
        src, dst, ct = dag['np'][r]
        val_new = np.bincount(src, weights=U[ct] * val[dst], minlength=dag['nnodes'])
        dv_new = np.bincount(src, weights=U[ct] * dv[dst] + V[ct] * val[dst], minlength=dag['nnodes'])
        val += val_new; dv += dv_new
    return val[dag['start_np']], dv[dag['start_np']]


def to_np(dag, np):
    dag['np'] = {r: (np.array(s, dtype=np.int64), np.array(t, dtype=np.int64), np.array(c, dtype=np.int64))
                 for r, (s, t, c) in dag['layers'].items()}
    dag['start_np'] = np.array(dag['start'], dtype=np.int64)
    return dag


def eval_exact(dag, Unum):
    """Phi numerators: Phi(T) = S_T / Den^{m_T}; with integer U numerators the DP
    sum of products gives S_T exactly (each edge multiplies by one U numerator)."""
    val = [0] * dag['nnodes']
    val[0] = 1
    for r in sorted(dag['layers']):
        if r == 0:
            continue
        src, dst, ct = dag['layers'][r]
        for a, b, c in zip(src, dst, ct):
            val[a] += Unum[c] * val[b]
    return [val[s] for s in dag['start']]


def eval_series(dag, Upoly, N, np):
    """Upoly: array (ntypes, N+1) of python-int objects. Returns Phi as polys."""
    nn = dag['nnodes']
    val = np.zeros((nn, N + 1), dtype=object)
    val[:, :] = 0
    val[0, 0] = 1
    for r in sorted(dag['layers']):
        if r == 0:
            continue
        src, dst, ct = dag['np'][r]
        Uc = Upoly[ct]
        Vd = val[dst]
        prod = np.zeros((len(src), N + 1), dtype=object)
        prod[:, :] = 0
        for a in range(N + 1):
            for b in range(N + 1 - a):
                prod[:, a + b] += Uc[:, a] * Vd[:, b]
        for col in range(N + 1):
            np.add.at(val[:, col], src, prod[:, col])
    return val[dag['start_np']]
