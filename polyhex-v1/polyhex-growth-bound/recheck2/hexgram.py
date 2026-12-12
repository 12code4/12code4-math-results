"""Independent re-implementation (second implementation) of the DFS state-passing grammar for
fixed polyhexes (site animals on the triangular lattice).

Conventions (written from the mathematical description only):
  axial coords, D = [(1,0),(1,-1),(0,-1),(-1,0),(-1,1),(0,1)], rot(q,r) = (q+r,-q)
  maps D[i] -> D[i+1].  A non-root node is stored in its *normalised frame*:
  translate so the node is the origin and rotate so the incoming direction is 0
  (the parent is then at D[3] = (-1,0)).  Non-root child order in that frame:
  5,0,1,2,4 (= k-1,k,k+1,k+2,k-2; k+3 is the parent).  Root order 0..5.
  State = bitmask over the window W = {cells at hex distance <= R from origin}.
"""
import itertools, sys

D = [(1, 0), (1, -1), (0, -1), (-1, 0), (-1, 1), (0, 1)]


def rot(p, k=1):
    q, r = p
    for _ in range(k % 6):
        q, r = q + r, -q
    return (q, r)


def hdist(p):
    q, r = p
    return (abs(q) + abs(r) + abs(q + r)) // 2


ORDER_NONROOT = [5, 0, 1, 2, 4]
ORDER_ROOT = [0, 1, 2, 3, 4, 5]


class Grammar:
    def __init__(self, R):
        self.R = R
        self.W = sorted([(q, r) for q in range(-R, R + 1) for r in range(-R, R + 1) if hdist((q, r)) <= R])
        self.idx = {p: i for i, p in enumerate(self.W)}
        self.n = len(self.W)
        self.full = (1 << self.n) - 1
        self.O = 1 << self.idx[(0, 0)]
        self.NB = [1 << self.idx[d] for d in D]
        self.Nall = 0
        for b in self.NB:
            self.Nall |= b
        # entry map for child in direction d (child frame cell p <-> parent frame rot(p,d)+D[d])
        self.ent = []
        for d in range(6):
            pairs = []
            for p in self.W:
                q = rot(p, d)
                q = (q[0] + D[d][0], q[1] + D[d][1])
                if q in self.idx:
                    pairs.append((self.idx[q], self.idx[p]))  # parent bit -> child bit
            self.ent.append(pairs)
        # exit representation: subset of W, w meaning child-frame cell (-1,0)+w,
        # i.e. parent-frame cell rot(w,d).  restrict: parent-frame S -> exit word.
        self.back = []  # back[d]: list of (exit bit, parent-frame bit)
        for d in range(6):
            self.back.append([(i, self.idx[rot(w, d)]) for i, w in enumerate(self.W)])
        # cache tables per byte for speed
        self._entcache = {}
        self._backcache = {}
        self.par = (-1, 0)
        self.restr = []  # exit bit i <-> own-frame cell (-1,0)+W[i], if in W
        for i, w in enumerate(self.W):
            c = (w[0] - 1, w[1])
            self.restr.append((i, self.idx[c]) if c in self.idx else None)

    def _bytetab(self, pairs, srcbits):
        # build per-byte lookup tables mapping source bits -> destination mask
        nb = (srcbits + 7) // 8
        tabs = []
        m = {s: dst for s, dst in pairs}
        for b in range(nb):
            t = [0] * 256
            for v in range(256):
                acc = 0
                for j in range(8):
                    if v >> j & 1:
                        s = 8 * b + j
                        if s in m:
                            acc |= 1 << m[s]
                t[v] = acc
            tabs.append(t)
        return tabs

    @staticmethod
    def _apply(tabs, x):
        acc = 0
        b = 0
        while x:
            acc |= tabs[b][x & 255]
            x >>= 8
            b += 1
        return acc

    def build_tables(self):
        self.T_ent = [self._bytetab(self.ent[d], self.n) for d in range(6)]
        # back[d]: exit bit i -> parent bit
        self.T_back = [self._bytetab(self.back[d], self.n) for d in range(6)]
        self.T_restr = self._bytetab([(c, i) for x in self.restr if x for (i, c) in [x]], self.n)

    def entry(self, S, d):
        return self._apply(self.T_ent[d], S)

    def backmap(self, o, d):
        return self._apply(self.T_back[d], o)

    def restrict(self, S):
        return self._apply(self.T_restr, S)

    def allowed(self, S, root=False):
        order = ORDER_ROOT if root else ORDER_NONROOT
        return [d for d in order if not (S & self.NB[d])]


def closure(G, verbose=True):
    """Compute the reachable types and productive exit sets (least fixed point)."""
    G.build_tables()
    root_S = G.O
    types = {}      # type mask -> set of exits
    order = []
    def add(t):
        if t not in types:
            types[t] = set()
            order.append(t)
    # root children
    Sr = root_S | G.Nall
    work_changed = True
    it = 0
    while work_changed:
        work_changed = False
        it += 1
        # root: discover child types (needs exits)
        def run(S, dirs, register_exit):
            states = {S | G.Nall}
            for d in dirs:
                new = set(states)
                for Sv in states:
                    ct = G.entry(Sv, d)
                    add(ct)
                    for o in types[ct]:
                        new.add(Sv | G.backmap(o, d))
                states = new
            return states
        run(root_S, G.allowed(root_S, True), None)
        i = 0
        while i < len(order):
            t = order[i]
            i += 1
            fin = run(t, G.allowed(t), None)
            outs = {G.restrict(Sv) for Sv in fin}
            if not outs <= types[t]:
                types[t] |= outs
                work_changed = True
        if verbose:
            print(f"  closure pass {it}: types={len(types)} vars={sum(len(v) for v in types.values())}", flush=True)
    return types, order


def compile_system(G, types):
    """Expand into explicit polynomials.  Returns (vars, polys, rootpoly) where
    vars = list of (type, exit), polys[i] = dict{sorted tuple of var ids: coeff}
    so that Y_i = x * sum coeff * prod Y_j; rootpoly likewise for the root
    (sum over root derivations = sum_n n*A(n) x^n upper bound)."""
    from collections import defaultdict
    var = []
    vid = {}
    for t in sorted(types):
        for o in sorted(types[t]):
            vid[(t, o)] = len(var)
            var.append((t, o))

    def expand(S, dirs):
        # states: dict (Sv, monomial tuple) -> coeff
        st = defaultdict(int)
        st[(S | G.Nall, ())] = 1
        for d in dirs:
            new = defaultdict(int)
            for (Sv, mon), c in st.items():
                new[(Sv, mon)] += c          # skip child d
                ct = G.entry(Sv, d)
                for o in types[ct]:
                    new[(Sv | G.backmap(o, d), mon + (vid[(ct, o)],))] += c
            st = new
        return st

    polys = [defaultdict(int) for _ in var]
    for t in types:
        for (Sv, mon), c in expand(t, G.allowed(t)).items():
            polys[vid[(t, G.restrict(Sv))]][tuple(sorted(mon))] += c
    root = defaultdict(int)
    for (Sv, mon), c in expand(G.O, G.allowed(G.O, True)).items():
        root[tuple(sorted(mon))] += c
    return var, [dict(p) for p in polys], dict(root)
