"""N1-grammar type system (independent checker, written from the spec only).

N1 rule.  Node x, parent w = v+z, grandparent v:
  P(x) = {v, w} u ch(v) u {children of w queued before x}
         u {v+z'+z : v+z' the child of v queued just before w, and v+z' has a child in direction z}
children of x avoid N[P(x)].  Root: all 2d directions.  Root child: P = {r} u earlier root children.

Directions: index 2a = +e_a, 2a+1 = -e_a; children in increasing index = BFS queue order.
Type (K, A): K = child mask of a non-root node u, A = allowed masks of its children (in order).

Child i of T = (K, A) (c_i = u + e_{k_i}) with b_i = [k_i in K_{i-1}] and child set S subset of A_i:
  grandchild x_t = c_i + e_t (t in S) has
  blocked(x_t) = OR_{q in {0} u e_K} bl(x_t - q)                      (v, ch(v), incl. w)
               | b_i * bl(x_t - (e_{k_{i-1}} + e_{k_i}))              (the one cousin)
               | OR_{t' in S, t' < t} bl(x_t - (c_i + e_t'))          (earlier children of w)
  with bl(delta) = {s : |delta + e_s|_1 <= 1}; allowed = FULL & ~blocked.
  [N[P u Q] = N[P] u N[Q], so blocked masks are unions of single-cell masks.]
The child type depends on (A_i, base masks, S) only -> "key" = (A_i, base tuple).

Phi(T) = e_0^T M_0 M_1 ... M_{m-1} 1, with 2x2 matrices
  M_i[b][b'] = sum_{S subset A_i, [k_{i+1} in S] = b'} U[ct(key_i(b), S)]   (i < m-1),
  last factor: column (sum_S U[ct(key_{m-1}(b), S)])_b.
key_i(1) exists only if i > 0 and k_i in A_{i-1}; otherwise that row is identically 0.
"""
import numpy as np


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
    s = m
    out = []
    while True:
        out.append(s)
        if s == 0:
            break
        s = (s - 1) & m
    return out


class N1:
    def __init__(self, d):
        self.d = d
        D = self.D = 2 * d
        self.FULL = (1 << D) - 1
        self.vec = []
        for s in range(D):
            v = [0] * d
            v[s // 2] = 1 if s % 2 == 0 else -1
            self.vec.append(tuple(v))
        self.zero = tuple([0] * d)
        self._bl = {}
        # sib[t][t2] = bl(e_t - e_t2)
        self.sib = [[self.bl(self.sub(self.vec[t], self.vec[t2])) for t2 in range(D)] for t in range(D)]

    def add(self, a, b):
        return tuple(p + q for p, q in zip(a, b))

    def sub(self, a, b):
        return tuple(p - q for p, q in zip(a, b))

    def bl(self, delta):
        r = self._bl.get(delta)
        if r is None:
            r = 0
            for s, e in enumerate(self.vec):
                if sum(abs(p + q) for p, q in zip(delta, e)) <= 1:
                    r |= 1 << s
            self._bl[delta] = r
        return r

    # ---- root -----------------------------------------------------------
    def root_type(self, Kr):
        ks = bits(Kr)
        A = []
        for i, k in enumerate(ks):
            m = self.bl(self.vec[k])  # q = r = origin
            for k2 in ks[:i]:
                m |= self.bl(self.sub(self.vec[k], self.vec[k2]))
            A.append(self.FULL & ~m)
        return (Kr, tuple(A))

    def root_types(self):
        return [self.root_type(Kr) for Kr in range(1 << self.D)]

    # ---- keys ---------------------------------------------------------------
    def key(self, T, i, b):
        K, A = T
        ks = bits(K)
        k = ks[i]
        Q = [self.zero] + [self.vec[k2] for k2 in ks]
        base = []
        for t in bits(A[i]):
            x = self.add(self.vec[k], self.vec[t])
            m = 0
            for q in Q:
                m |= self.bl(self.sub(x, q))
            if b:
                m |= self.bl(self.sub(self.vec[t], self.vec[ks[i - 1]]))
            base.append(m)
        return (A[i], tuple(base))

    def key_children(self, key):
        """list of (S, child type) for all S subset A_i."""
        Ai, base = key
        pos = {t: j for j, t in enumerate(bits(Ai))}
        FULL = self.FULL
        sib = self.sib
        out = []
        for S in submasks(Ai):
            ts = bits(S)
            al = []
            for idx, t in enumerate(ts):
                m = base[pos[t]]
                st = sib[t]
                for t2 in ts[:idx]:
                    m |= st[t2]
                al.append(FULL & ~m)
            out.append((S, (S, tuple(al))))
        return out


class Structure:
    """Types, keys and flat entry arrays for Phi.  Built either by closure from the
    root types (types=None) or for a given list of types (closure is then checked:
    child types not in the list are collected in self.missing)."""

    def __init__(self, G, types=None, verbose=False):
        self.G = G
        D = G.D
        closure = types is None
        if closure:
            order = []
            index = {}
            for T in G.root_types():
                if T not in index:
                    index[T] = len(order); order.append(T)
        else:
            order = list(types)
            index = {T: i for i, T in enumerate(order)}
        self.missing = set()
        keyidx = {}
        key_S = []   # per key: list of S
        key_ct = []  # per key: list of child type ids (-1 if missing)
        tkeys = []   # per type: list of (key0, key1, knext)
        q = 0
        while q < len(order):
            T = order[q]; q += 1
            K, A = T
            ks = bits(K)
            m = len(ks)
            row = []
            for i in range(m):
                kk = []
                for b in (0, 1):
                    if b == 1 and not (i > 0 and (A[i - 1] >> ks[i]) & 1):
                        kk.append(-1); continue
                    key = G.key(T, i, b)
                    kid = keyidx.get(key)
                    if kid is None:
                        kid = len(key_S); keyidx[key] = kid
                        Ss = []; cts = []
                        for S, ct in G.key_children(key):
                            cid = index.get(ct)
                            if cid is None:
                                if closure:
                                    cid = index[ct] = len(order); order.append(ct)
                                else:
                                    self.missing.add(ct); cid = -1
                            Ss.append(S); cts.append(cid)
                        key_S.append(Ss); key_ct.append(cts)
                    kk.append(kid)
                row.append((kk[0], kk[1], ks[i + 1] if i + 1 < m else -1))
            tkeys.append(row)
            if verbose and q % 5000 == 0:
                print(f"  processed {q} types, {len(order)} known, {len(key_S)} keys", flush=True)
        self.order = order
        self.index = index
        self.nt = len(order)
        self.nkeys = len(key_S)
        # flat entries
        lens = np.array([len(s) for s in key_S], dtype=np.int64)
        self.off = np.zeros(self.nkeys + 1, dtype=np.int64)
        np.cumsum(lens, out=self.off[1:])
        self.E = int(self.off[-1])
        self.eS = np.fromiter((S for Ss in key_S for S in Ss), dtype=np.int32, count=self.E)
        self.ect = np.fromiter((c for cs in key_ct for c in cs), dtype=np.int64, count=self.E)
        del key_S, key_ct
        # per (type, position) arrays
        self.m = np.array([len(r) for r in tkeys], dtype=np.int64)
        M = int(self.m.max()) if self.nt else 0
        self.maxm = M
        self.k0 = np.full((self.nt, max(M, 1)), -1, dtype=np.int64)
        self.k1 = np.full((self.nt, max(M, 1)), -1, dtype=np.int64)
        self.kn = np.full((self.nt, max(M, 1)), -1, dtype=np.int64)
        for t, r in enumerate(tkeys):
            for i, (a, b, c) in enumerate(r):
                self.k0[t, i] = a; self.k1[t, i] = b; self.kn[t, i] = c
        self.roots = [index[T] for T in G.root_types() if T in index]
        # pairs (key, s) actually needed for W1
        need = set()
        for t, r in enumerate(tkeys):
            for (a, b, c) in r:
                if c >= 0:
                    need.add((a, c))
                    if b >= 0:
                        need.add((b, c))
        self.need = sorted(need)
        self.pair_id = {p: j for j, p in enumerate(self.need)}
        # index arrays into the W1 table
        self.p0 = np.full_like(self.k0, -1); self.p1 = np.full_like(self.k0, -1)
        for t, r in enumerate(tkeys):
            for i, (a, b, c) in enumerate(r):
                if c >= 0:
                    self.p0[t, i] = self.pair_id[(a, c)]
                    if b >= 0:
                        self.p1[t, i] = self.pair_id[(b, c)]
        # for each needed pair, the entry positions with bit c: build a flat list of entries
        ekey = np.repeat(np.arange(self.nkeys, dtype=np.int64), lens)
        self.ekey = ekey
        # entries-with-bit lists, grouped by pair (for W1 = sum over entries in group)
        parts = []; poff = [0]
        for (a, c) in self.need:
            lo, hi = self.off[a], self.off[a + 1]
            sel = np.nonzero((self.eS[lo:hi] >> c) & 1)[0] + lo
            parts.append(sel); poff.append(poff[-1] + len(sel))
        self.pent = np.concatenate(parts).astype(np.int64) if parts else np.zeros(0, np.int64)
        self.poff = np.array(poff, dtype=np.int64)
        self.npairent = len(self.pent)

    # ---- generic evaluation given per-key totals and per-pair W1 -------------
    def _W(self, vals):
        """vals = value per entry.  Returns (Wtot per key, W1 per pair)."""
        Wt = np.add.reduceat(vals, self.off[:-1]) if self.E else vals[:0]
        pv = vals[self.pent]
        # groups may be empty -> handle with cumsum
        cs = np.concatenate([[0], np.cumsum(pv)]) if pv.dtype != object else None
        if cs is not None:
            W1 = cs[self.poff[1:]] - cs[self.poff[:-1]]
        else:
            W1 = np.array([sum(pv[self.poff[j]:self.poff[j + 1]]) for j in range(len(self.need))], dtype=object)
        return Wt, W1

    def phi(self, U):
        vals = U[self.ect]
        Wt, W1 = self._W(vals)
        return self._prod(Wt, W1)

    def _mats(self, Wt, W1, i, act):
        a = self.k0[act, i]; b = self.k1[act, i]
        pa = self.p0[act, i]; pb = self.p1[act, i]
        hasb = b >= 0
        T0 = Wt[a]
        T1 = np.where(hasb, Wt[np.maximum(b, 0)], 0.0)
        last = self.kn[act, i] < 0
        X01 = np.where(last, 0.0, W1[np.maximum(pa, 0)])
        X11 = np.where(last | ~hasb, 0.0, W1[np.maximum(pb, 0)])
        return T0, T1, X01, X11, last

    def _prod(self, Wt, W1):
        nt = self.nt
        L0 = np.ones(nt); L1 = np.zeros(nt)
        out = np.ones(nt)  # leaves (m=0): Phi = 1
        for i in range(self.maxm):
            act = np.nonzero(self.m > i)[0]
            T0, T1, X01, X11, last = self._mats(Wt, W1, i, act)
            l0 = L0[act]; l1 = L1[act]
            # M[b][1] = X_b1, M[b][0] = T_b - X_b1 ; last: column T_b
            n1 = l0 * X01 + l1 * X11
            n0 = l0 * (T0 - X01) + l1 * (T1 - X11)
            fin = act[last]
            out[fin] = (l0 * T0 + l1 * T1)[last]
            L0[act] = n0; L1[act] = n1
        return out

    def phi_jvp(self, U, V):
        vals = U[self.ect]; dvals = V[self.ect]
        Wt, W1 = self._W(vals); dWt, dW1 = self._W(dvals)
        nt = self.nt
        L0 = np.ones(nt); L1 = np.zeros(nt); dL0 = np.zeros(nt); dL1 = np.zeros(nt)
        out = np.ones(nt); dout = np.zeros(nt)
        for i in range(self.maxm):
            act = np.nonzero(self.m > i)[0]
            T0, T1, X01, X11, last = self._mats(Wt, W1, i, act)
            dT0, dT1, dX01, dX11, _ = self._mats(dWt, dW1, i, act)
            l0 = L0[act]; l1 = L1[act]; dl0 = dL0[act]; dl1 = dL1[act]
            n1 = l0 * X01 + l1 * X11
            n0 = l0 * (T0 - X01) + l1 * (T1 - X11)
            dn1 = dl0 * X01 + l0 * dX01 + dl1 * X11 + l1 * dX11
            dn0 = dl0 * (T0 - X01) + l0 * (dT0 - dX01) + dl1 * (T1 - X11) + l1 * (dT1 - dX11)
            fin = act[last]
            out[fin] = (l0 * T0 + l1 * T1)[last]
            dout[fin] = (dl0 * T0 + l0 * dT0 + dl1 * T1 + l1 * dT1)[last]
            L0[act] = n0; L1[act] = n1; dL0[act] = dn0; dL1[act] = dn1
        return out, dout

    # ---- exact: Phi numerators with integer U numerators ----------------------
    def phi_exact(self, Unum):
        """Unum: list of python ints (>=0).  Returns list S_T with Phi(T) = S_T / Den^{m_T}
        when U = Unum/Den.  Sums done in int64 limbs (each limb < 2^24, group sizes < 2^20
        so partial sums < 2^44: exact), recombined in Python ints."""
        assert self.E < (1 << 39)
        mx = max(Unum)
        nl = max(1, (mx.bit_length() + 23) // 24)
        Wt = [0] * self.nkeys
        W1 = [0] * len(self.need)
        for l in range(nl):
            limb = np.array([(u >> (24 * l)) & 0xFFFFFF for u in Unum], dtype=np.int64)
            v = limb[self.ect]
            wt = np.add.reduceat(v, self.off[:-1])
            cs = np.concatenate([[0], np.cumsum(v[self.pent])]).astype(np.int64)
            w1 = cs[self.poff[1:]] - cs[self.poff[:-1]]
            assert cs[-1] < (1 << 62) and wt.max() < (1 << 62)
            sh = 24 * l
            Wt = [a + (int(b) << sh) for a, b in zip(Wt, wt.tolist())]
            W1 = [a + (int(b) << sh) for a, b in zip(W1, w1.tolist())]
        out = []
        for t in range(self.nt):
            m = int(self.m[t])
            if m == 0:
                out.append(1); continue
            l0, l1 = 1, 0
            for i in range(m):
                a = int(self.k0[t, i]); b = int(self.k1[t, i])
                T0 = Wt[a]; T1 = Wt[b] if b >= 0 else 0
                if i == m - 1:
                    out.append(l0 * T0 + l1 * T1)
                else:
                    X01 = W1[int(self.p0[t, i])]
                    X11 = W1[int(self.p1[t, i])] if b >= 0 else 0
                    l0, l1 = l0 * (T0 - X01) + l1 * (T1 - X11), l0 * X01 + l1 * X11
        return out

    # ---- truncated power series ------------------------------------------------
    def phi_series(self, Up, N):
        """Up: int64 array (nt, N+1).  Returns Phi as (nt, N+1) truncated series."""
        vals = Up[self.ect]                       # (E, N+1)
        Wt = np.add.reduceat(vals, self.off[:-1], axis=0)
        cs = np.concatenate([np.zeros((1, N + 1), np.int64), np.cumsum(vals[self.pent], axis=0)])
        W1 = cs[self.poff[1:]] - cs[self.poff[:-1]]

        def mul(a, b):
            r = np.zeros_like(a)
            for p in range(N + 1):
                r[:, p:] += a[:, p:p + 1] * b[:, :N + 1 - p]
            return r
        nt = self.nt
        L0 = np.zeros((nt, N + 1), np.int64); L0[:, 0] = 1
        L1 = np.zeros((nt, N + 1), np.int64)
        out = np.zeros((nt, N + 1), np.int64); out[:, 0] = 1
        Z = np.zeros((1, N + 1), np.int64)
        Wt_ = np.concatenate([Wt, Z]); W1_ = np.concatenate([W1, Z])  # index -1 -> zero row
        for i in range(self.maxm):
            act = np.nonzero(self.m > i)[0]
            a = self.k0[act, i]; b = self.k1[act, i]
            last = self.kn[act, i] < 0
            T0 = Wt_[a]; T1 = Wt_[b]
            pa = np.where(last, -1, self.p0[act, i]); pb = np.where(last, -1, self.p1[act, i])
            X01 = W1_[pa]; X11 = W1_[pb]
            l0 = L0[act]; l1 = L1[act]
            n1 = mul(l0, X01) + mul(l1, X11)
            n0 = mul(l0, T0 - X01) + mul(l1, T1 - X11)
            fin = act[last]
            out[fin] = (mul(l0, T0) + mul(l1, T1))[last]
            L0[act] = n0; L1[act] = n1
        return out
