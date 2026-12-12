"""Reference (slow, direct-product) builder for the generalised DFS window grammar.

Generalises dfs_state.py to
  * any window W (finite set of cells in the node frame, containing 0 and N(0)),
  * any non-root neighbour order (relative to the incoming direction, frame with
    parent at d_3), and any root order.

Spec (json): {"window": [[q,s],...], "order": [6 ints], "rootorder": [6 ints]}
  order/rootorder list direction indices 0..5 (d_0=(1,0), d_1=(1,-1), d_2=(0,-1),
  d_3=(-1,0), d_4=(-1,1), d_5=(0,1)), in node frame (incoming direction rotated to d_0).

Grammar (paper's rules 1-4, generalised):
  child c = d_k of a node: child frame u -> rho^{-k}(u - d_k);
  child entry state = (Sigma moved to child frame) ∩ W;
  child exit region X_k = (W moved to child frame) ∩ W   (parent's window in child frame);
  node exit state = Sigma_final ∩ X  (empty for the root).
Because X_k depends on the slot k unless W is rotation invariant, a non-root type is
the pair (S, X) (entry state, exit region).  For W = B_R all X_k coincide and the
system is exactly that of dfs_state.py.
"""
import json, sys
from itertools import combinations

D = [(1, 0), (1, -1), (0, -1), (-1, 0), (-1, 1), (0, 1)]
def add(a, b): return (a[0] + b[0], a[1] + b[1])
def sub(a, b): return (a[0] - b[0], a[1] - b[1])
def hd(p): return (abs(p[0]) + abs(p[1]) + abs(p[0] + p[1])) // 2
def rot(p): return (p[0] + p[1], -p[0])
def rotk(p, k):
    for _ in range(k % 6):
        p = rot(p)
    return p

def ball(R):
    return sorted((q, s) for q in range(-R, R + 1) for s in range(-R, R + 1) if hd((q, s)) <= R)

class Grammar:
    def __init__(self, spec):
        self.W = sorted(tuple(c) for c in spec["window"])
        self.order = list(spec["order"]); self.rootorder = list(spec["rootorder"])
        assert sorted(self.order) == list(range(6)) and sorted(self.rootorder) == list(range(6))
        assert (0, 0) in self.W and all(d in self.W for d in D), "W must contain 0 and N(0)"
        self.CELL = {c: i for i, c in enumerate(self.W)}
        self.X = [self.tomask(rotk(sub(w, D[k]), -k) for w in self.W) for k in range(6)]
        self.root = ('root', self.tomask([(0, 0)]), 0)

    def tomask(self, cells):
        m = 0
        for c in cells:
            i = self.CELL.get(c)
            if i is not None:
                m |= 1 << i
        return m

    def frommask(self, m):
        return [self.W[i] for i in range(len(self.W)) if m >> i & 1]

    def slots(self, t):
        kind, S, _ = t
        tested = set(self.frommask(S))
        order = self.rootorder if kind == 'root' else self.order
        res = [k for k in order if D[k] not in tested]
        if kind != 'root':
            assert not ({2, 3, 4} & set(res)), "d2,d3,d4 must be known tested"
        return res

    def child_type(self, sig, k):
        return ('n', self.tomask(rotk(sub(c, D[k]), -k) for c in self.frommask(sig)), self.X[k])

    def back(self, o, k):
        return self.tomask(add(rotk(p, k), D[k]) for p in self.frommask(o))

    def expand(self, t, gettype, outs):
        kind, S, X = t
        sl = self.slots(t)
        Sv = S | self.tomask(D[k] for k in sl)
        def chain(sig, kids):
            if not kids:
                yield sig, []
                return
            k = kids[0]
            ci = gettype(self.child_type(sig, k))
            for o in sorted(outs[ci]):
                for fin, terms in chain(sig | self.back(o, k), kids[1:]):
                    yield fin, [(ci, o)] + terms
        for r in range(len(sl) + 1):
            for C in combinations(sl, r):
                for fin, terms in chain(Sv, list(C)):
                    yield fin & X, terms

    def build(self, verbose=False):
        types, tlist, outs = {}, [], []
        def gettype(t):
            if t not in types:
                types[t] = len(tlist); tlist.append(t); outs.append(set())
            return types[t]
        gettype(self.root)
        changed, rnd = True, 0
        while changed:
            changed = False; rnd += 1
            i = 0
            while i < len(tlist):
                for o, _ in self.expand(tlist[i], gettype, outs):
                    if o not in outs[i]:
                        outs[i].add(o); changed = True
                i += 1
            if verbose:
                print(f" round {rnd}: types {len(tlist)} vars {sum(map(len, outs))}", flush=True)
        self.tlist, self.types, self.outs = tlist, types, outs
        var = {}
        for i in range(len(tlist)):
            for o in sorted(outs[i]):
                var[(i, o)] = len(var)
        rules = [[] for _ in var]
        for i, t in enumerate(tlist):
            for o, terms in self.expand(t, lambda tt: types[tt], outs):
                rules[var[(i, o)]].append(tuple(var[x] for x in terms))
        self.var, self.rules = var, rules
        return var, rules

def default_spec(R=2, order=(5, 0, 1, 2, 4, 3), rootorder=(0, 1, 2, 3, 4, 5)):
    return {"window": [list(c) for c in ball(R)], "order": list(order), "rootorder": list(rootorder)}

if __name__ == "__main__":
    import warnings; warnings.filterwarnings("ignore")
    import mpsolve
    spec = json.load(open(sys.argv[1])) if len(sys.argv) > 1 else default_spec()
    G = Grammar(spec)
    var, rules = G.build(verbose=True)
    maxk = max(len(x) for rr in rules for x in rr)
    S = mpsolve.System(rules, maxk=maxk)
    lo, hi, _ = S.critical()
    print(f"types={len(G.tlist)} vars={len(var)} terms={sum(map(len, rules))} growth~{1/lo:.10f}")
