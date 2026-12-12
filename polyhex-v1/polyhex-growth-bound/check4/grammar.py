"""Independent checker (check4): the DFS window grammar for polyhexes,
written from the mathematical description in paper/main.tex only.

Configuration
  order  : 6 direction offsets relative to the incoming direction, e.g. the
           paper's [-1, 0, 1, 2, -2, 3]  (node frame: incoming direction = d_0,
           parent at d_3; offset o means cell d_{o mod 6}).
  window : list of axial cells (node frame).  Default: hex ball B(0, R).
  root_order : order at the root (absolute frame); default d_0..d_5.
  exit_mode  : how a node restricts its exit state to the parent's window
     'union' : Sigma_m  ∩  d_3 + (union of the 6 rotations of W)
               (= Sigma_m ∩ B(d_3,R) for a ball; type-independent and lossless:
               the parent intersects with its own window anyway)
     'none'  : no restriction (lossless, more exit states)

States are bitmasks over the window cells.
"""
import itertools

D = [(1, 0), (1, -1), (0, -1), (-1, 0), (-1, 1), (0, 1)]
PAPER_ORDER = [-1, 0, 1, 2, -2, 3]


def rot(c, k=1):
    """rho^k, rho(a,b) = (a+b, -a): rho(d_j) = d_{j+1}."""
    a, b = c
    for _ in range(k % 6):
        a, b = a + b, -a
    return (a, b)


def add(u, v):
    return (u[0] + v[0], u[1] + v[1])


def sub(u, v):
    return (u[0] - v[0], u[1] - v[1])


def hexdist(c):
    a, b = c
    return (abs(a) + abs(b) + abs(a + b)) // 2


def ball(R, center=(0, 0)):
    return [add(center, (a, b)) for a in range(-R, R + 1) for b in range(-R, R + 1)
            if hexdist((a, b)) <= R]


class Grammar:
    def __init__(self, order=PAPER_ORDER, window=None, R=2, root_order=range(6),
                 exit_mode='union'):
        self.order = [o % 6 for o in order]
        assert sorted(self.order) == list(range(6)), "order must be a permutation"
        self.root_order = [o % 6 for o in root_order]
        assert sorted(self.root_order) == list(range(6))
        W = list(window) if window is not None else ball(R)
        assert len(set(W)) == len(W)
        self.W = W
        self.idx = {c: i for i, c in enumerate(W)}
        self.n = len(W)
        for d in D:
            assert d in self.idx, "window must contain N(0)"
        self.exit_mode = exit_mode
        # child-entry maps T_k (parent frame -> child frame, child at d_k) and
        # exit maps U_k (child frame -> parent frame), as cell-index maps
        self.Tmap = []
        self.Umap = []
        for k in range(6):
            tm, um = [], []
            for c in W:
                tc = rot(sub(c, D[k]), -k)
                tm.append(self.idx.get(tc, -1))
                uc = add(D[k], rot(c, k))
                um.append(self.idx.get(uc, -1))
            self.Tmap.append(tm)
            self.Umap.append(um)
        if exit_mode == 'union':
            X = set()
            for k in range(6):
                for c in W:
                    X.add(add((-1, 0), rot(c, k)))
            self.Xmask = self.mask(c for c in W if c in X)
        elif exit_mode == 'none':
            self.Xmask = (1 << self.n) - 1
        else:
            raise ValueError(exit_mode)
        self.dbit = [1 << self.idx[d] for d in D]
        self.origin_in_W = (0, 0) in self.idx

    def mask(self, cells):
        m = 0
        for c in cells:
            m |= 1 << self.idx[c]
        return m

    def cells(self, m):
        return [self.W[i] for i in range(self.n) if m >> i & 1]

    def apply(self, tab, m):
        r = 0
        i = 0
        while m:
            if m & 1:
                j = tab[i]
                if j >= 0:
                    r |= 1 << j
            m >>= 1
            i += 1
        return r

    def child_state(self, k, sigma):
        return self.apply(self.Tmap[k], sigma)

    def lift_exit(self, k, o):
        return self.apply(self.Umap[k], o)

    def root_type(self):
        return (True, self.mask([(0, 0)]) if self.origin_in_W else 0)

    def free_list(self, t):
        isroot, S = t
        ordr = self.root_order if isroot else self.order
        return [k for k in ordr if not S & self.dbit[k]]

    def exit_of(self, t, sigma):
        return 0 if t[0] else sigma & self.Xmask

    # ------------------------------------------------------------------
    def closure(self, verbose=False):
        """Least fixed point: reachable types and realizable exits."""
        t0 = self.root_type()
        types = {t0: 0}
        tlist = [t0]
        exits = [set()]
        rnd = 0
        while True:
            rnd += 1
            changed = False
            i = 0
            while i < len(tlist):
                t = tlist[i]
                S = t[1]
                F = self.free_list(t)
                cur = {S | sum(self.dbit[k] for k in F)}
                for k in F:
                    nxt = set(cur)
                    for sig in cur:
                        ct = (False, self.child_state(k, sig))
                        if ct not in types:
                            types[ct] = len(tlist)
                            tlist.append(ct)
                            exits.append(set())
                            changed = True
                        for o in exits[types[ct]]:
                            nxt.add(sig | self.lift_exit(k, o))
                    cur = nxt
                ex = {self.exit_of(t, s) for s in cur}
                if not ex <= exits[i]:
                    exits[i] |= ex
                    changed = True
                i += 1
            if verbose:
                print('round', rnd, len(tlist), sum(map(len, exits)))
            if not changed:
                break
        self.types = types
        self.tlist = tlist
        self.exits = [sorted(e) for e in exits]
        self.var = {}
        self.vlist = []
        for ti, t in enumerate(tlist):
            for o in self.exits[ti]:
                self.var[(ti, o)] = len(self.vlist)
                self.vlist.append((ti, o))
        return len(tlist), len(self.vlist)

    # ------------------------------------------------------------------
    def build_dag(self):
        """Factored ('chain') form of the system.

        Node = (type, level i, Sigma).  P[start] = 1; skip edge weight 1;
        take edge weight Y[child var]; Y_{t,o} = x * sum_{end nodes with exit o} P.
        Returns dict of python lists.  This is only an evaluation scheme for the
        expanded polynomials of eq. (sys): by distributivity it computes exactly
        sum over (choice, exit sequence) of the products."""
        nodes = []          # (type, level)
        edges = []          # (level_from, src, dst, var or -1)
        ends = []           # (node, Y var)
        for ti, t in enumerate(self.tlist):
            S = t[1]
            F = self.free_list(t)
            s0 = S | sum(self.dbit[k] for k in F)
            cur = {s0: len(nodes)}
            nodes.append((ti, 0))
            for lev, k in enumerate(F):
                nxt = {}

                def node(sig):
                    if sig not in nxt:
                        nxt[sig] = len(nodes)
                        nodes.append((ti, lev + 1))
                    return nxt[sig]
                for sig, a in cur.items():
                    edges.append((lev, a, node(sig), -1))
                    ct = self.types[(False, self.child_state(k, sig))]
                    for o in self.exits[ct]:
                        edges.append((lev, a, node(sig | self.lift_exit(k, o)),
                                      self.var[(ct, o)]))
                cur = nxt
            for sig, a in cur.items():
                ends.append((a, self.var[(ti, self.exit_of(t, sig))]))
        self.dag = dict(nodes=nodes, edges=edges, ends=ends)
        return self.dag

    def monomial_count(self):
        """Number of monomials of eq. (sys), counted with multiplicity
        (= number of (choice, exit-sequence) tuples = number of DAG paths)."""
        d = self.dag
        cnt = [0] * len(d['nodes'])
        for i, (ti, lev) in enumerate(d['nodes']):
            if lev == 0:
                cnt[i] = 1
        for (lev, a, b, v) in sorted(d['edges'], key=lambda e: e[0]):
            cnt[b] += cnt[a]
        return sum(cnt[a] for a, v in d['ends'])
