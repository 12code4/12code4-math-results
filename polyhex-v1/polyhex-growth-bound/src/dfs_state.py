"""DFS tree grammar with tested-cell state passing (attribute grammar), polyhexes.

Encoding (injective): DFS from a root; when a node v is visited it tests every untested
lattice neighbour; the occupied ones become v's children (in a fixed order relative to
v's incoming direction) and are then visited recursively in that order.  The resulting
direction-labelled tree determines P.

Grammar (over-approximation): every node carries the set S of cells within hex-distance
R of it that are known to be tested; anything outside the window is forgotten (treated
as untested).  Forgetting only enlarges the set of allowed children, so every real DFS
tree is produced by the grammar, and #P_n <= #derivations with n nodes.

Variables: Y[t][o] = GF of subtrees whose root has entry type t and which return exit
state o (tested cells, in the root's frame, restricted to the cells the parent can see).
"""
import sys
from itertools import combinations

D = [(1, 0), (1, -1), (0, -1), (-1, 0), (-1, 1), (0, 1)]
DI = {d: k for k, d in enumerate(D)}
def add(a, b): return (a[0] + b[0], a[1] + b[1])
def sub(a, b): return (a[0] - b[0], a[1] - b[1])
def hd(p): return (abs(p[0]) + abs(p[1]) + abs(p[0] + p[1])) // 2
def rot(p): return (p[0] + p[1], -p[0])
def rotk(p, k):
    for _ in range(k % 6):
        p = rot(p)
    return p

R = 2
ORDER = [-1, 0, 1, 2, -2, 3]   # relative order (only free ones matter)
W = None
CELL = None

def setup(r):
    global R, W, CELL
    R = r
    W = sorted([(q, s) for q in range(-R, R + 1) for s in range(-R, R + 1) if hd((q, s)) <= R])
    CELL = {c: i for i, c in enumerate(W)}

def tomask(cells):
    m = 0
    for c in cells:
        i = CELL.get(c)
        if i is not None:
            m |= 1 << i
    return m

def frommask(m):
    return [W[i] for i in range(len(W)) if m >> i & 1]

def shift_mask(m, off, k=0):
    """cells of mask m (frame A) expressed in frame B where B-origin = A-cell 'off',
    then rotated by k; keep only those in window."""
    return tomask(rotk(sub(c, off), k) for c in frommask(m))

# type = (inc_known, mask) ; frame rotated so incoming dir = 0 (parent at D[3]).
# root type = ('root', mask_of_root_only)

def children_slots(t):
    kind, S = t
    tested = set(frommask(S))
    if kind == 'root':
        order = list(range(6))
    else:
        order = [o % 6 for o in ORDER]
    return [D[k] for k in order if D[k] not in tested]

def child_type(Sv, c):
    """Sv: tested mask in v-frame (v non-root, incoming 0) when about to visit child c."""
    k = DI[c]            # incoming direction of c
    # new frame: origin at c, rotate by -k so incoming becomes 0
    return ('n', shift_mask(Sv, c, -k))

def back(o_mask_child, c):
    """child's exit state (child frame, rotated) -> v-frame cells inside v's window."""
    k = DI[c]
    cells = [add(rotk(p, k), c) for p in frommask(o_mask_child)]
    return tomask(cells)

def parent_visible_mask(t):
    """cells (in this node's frame) that land in the parent's window."""
    kind, _ = t
    if kind == 'root':
        return 0
    par = D[3]
    return tomask([c for c in W if hd(sub(c, par)) <= R])

def build(r=2, verbose=True):
    setup(r)
    root = ('root', tomask([(0, 0)]))
    types = {}
    tlist = []
    outs = []   # set of exit masks per type (already restricted to parent-visible)
    def gettype(t):
        if t not in types:
            types[t] = len(tlist); tlist.append(t); outs.append(set())
        return types[t]
    gettype(root)
    changed = True
    rnd = 0
    while changed:
        changed = False
        rnd += 1
        i = 0
        while i < len(tlist):
            t = tlist[i]
            for o in expand_outputs(t, gettype, tlist, outs):
                if o not in outs[i]:
                    outs[i].add(o); changed = True
            i += 1
        if verbose:
            print(f" round {rnd}: types {len(tlist)}, vars {sum(len(s) for s in outs)}", flush=True)
    return tlist, types, outs

def run_chain(t, Sv, kids, gettype, tlist, outs, want_terms):
    """Enumerate processing of children kids (list) starting from mask Sv.
    Yields (final_mask, list of (child_type_index, child_out)) ."""
    if not kids:
        yield Sv, []
        return
    c = kids[0]
    ct = child_type(Sv, c) if t[0] != 'root' else child_type_root(Sv, c)
    ci = gettype(ct)
    for o in list(outs[ci]):
        S2 = Sv | (back(o, c) if t[0] != 'root' else back_root(o, c))
        for fin, terms in run_chain(t, S2, kids[1:], gettype, tlist, outs, want_terms):
            yield fin, [(ci, o)] + terms

def child_type_root(Sv, c):
    k = DI[c]
    return ('n', shift_mask(Sv, c, -k))

def back_root(o, c):
    return back(o, c)

def expand(t, gettype, tlist, outs):
    kind, S = t
    slots = children_slots(t)
    Sv = S | tomask(slots)  # everything tested after v's tests
    vis = parent_visible_mask(t)
    for r in range(len(slots) + 1):
        for C in combinations(slots, r):
            for fin, terms in run_chain(t, Sv, list(C), gettype, tlist, outs, True):
                yield fin & vis, terms

def expand_outputs(t, gettype, tlist, outs):
    res = set()
    for o, _ in expand(t, gettype, tlist, outs):
        res.add(o)
    return res

def equations(tlist, types, outs):
    var = {}
    for i, t in enumerate(tlist):
        for o in sorted(outs[i]):
            var[(i, o)] = len(var)
    rules = [[] for _ in var]
    for i, t in enumerate(tlist):
        for o, terms in expand(t, lambda tt: types[tt], tlist, outs):
            rules[var[(i, o)]].append(tuple(var[x] for x in terms))
    return var, rules

if __name__ == "__main__":
    import time, warnings
    warnings.filterwarnings("ignore")
    import mpsolve
    r = int(sys.argv[1])
    t0 = time.time()
    tlist, types, outs = build(r)
    var, rules = equations(tlist, types, outs)
    nterms = sum(len(x) for x in rules)
    maxk = max((len(x) for rr in rules for x in rr), default=0)
    print(f"R={r} types={len(tlist)} vars={len(var)} terms={nterms} maxk={maxk} build={time.time()-t0:.0f}s", flush=True)
    S = mpsolve.System(rules, maxk=max(maxk, 1))
    lo, hi, T = S.critical()
    print(f"R={r} bound~{1/lo:.8f} total={time.time()-t0:.0f}s")
