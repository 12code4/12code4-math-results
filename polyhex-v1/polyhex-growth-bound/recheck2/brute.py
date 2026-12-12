"""Brute-force sanity checks (second implementation):
 1. Redelmeier enumeration of fixed polyhexes, counts vs A001207.
 2. For every (P, root) with |P| <= NMAX: run the real DFS (global coordinates,
    spec order) and, in lock-step, the grammar (bitmask frames of hexgram.py);
    check (a) grammar state subset of real tested set at every step,
    (b) real untested set U subset of grammar-allowed set, children in grammar order,
    (c) every child entry type and every (type, exit) pair exists in the closure,
    (d) the direction-labelled tree decodes back to P, (e) trees pairwise distinct.
"""
import sys, time
sys.path.insert(0, __import__('os').path.dirname(__file__))
from hexgram import Grammar, closure, D, rot

R = int(sys.argv[1]) if len(sys.argv) > 1 else 2
NMAX = int(sys.argv[2]) if len(sys.argv) > 2 else 8
NCOUNT = int(sys.argv[3]) if len(sys.argv) > 3 else 10
A = [None, 1, 3, 11, 44, 186, 814, 3652, 16689, 77359, 362671, 1716033, 8182213]

def add(a, b): return (a[0] + b[0], a[1] + b[1])

# ---------- Redelmeier ----------
def redelmeier(nmax, store_upto):
    counts = [0] * (nmax + 1)
    store = []
    # lattice order: cell c > origin iff r>0 or (r==0 and q>0)
    def ok(c): return c[1] > 0 or (c[1] == 0 and c[0] >= 0)
    sys.setrecursionlimit(10000)
    def rec(poly, untried, seen):
        while untried:
            c = untried.pop()
            poly.append(c)
            n = len(poly)
            counts[n] += 1
            if n <= store_upto: store.append(frozenset(poly))
            if n < nmax:
                newc = [add(c, d) for d in D]
                newc = [x for x in newc if ok(x) and x not in seen]
                for x in newc: seen.add(x)
                rec(poly, list(untried) + newc, seen)
                for x in newc: seen.discard(x)
            poly.pop()
    rec([], [(0, 0)], {(0, 0)})
    return counts, store

t0 = time.time()
counts, polys = redelmeier(NCOUNT, NMAX)
print(f"Redelmeier counts n=1..{NCOUNT}: {counts[1:]}  match A001207: {counts[1:] == A[1:NCOUNT+1]}  ({time.time()-t0:.1f}s)", flush=True)

# ---------- DFS vs grammar ----------
G = Grammar(R)
types, _ = closure(G, verbose=False)
W = G.W

def frame_to_global(mask, v, k):
    return {add(v, rot(W[i], k)) for i in range(G.n) if mask >> i & 1}

def check(P, r):
    tested = {r}
    tree = []          # pre-order list of (depth, global direction label)
    fails = []
    def visit(v, k, S, depth):
        # S: grammar state bitmask in v's frame (frame rotation k; root k=0)
        root = k is None
        kk = 0 if root else k
        Sg = frame_to_global(S, v, kk)
        if not Sg <= tested: fails.append('entry state not subset of tested')
        if root:
            dirs = [0, 1, 2, 3, 4, 5]
        else:
            dirs = [(k - 1) % 6, k, (k + 1) % 6, (k + 2) % 6, (k - 2) % 6, (k + 3) % 6]
        U = [d for d in dirs if add(v, D[d]) not in tested]
        for d in U: tested.add(add(v, D[d]))
        kids = [d for d in U if add(v, D[d]) in P]
        allowed_local = G.allowed(S, root)
        allowed_global = [(d + kk) % 6 for d in allowed_local]
        if not set(U) <= set(allowed_global): fails.append('U not within allowed')
        if [d for d in allowed_global if d in kids] != kids: fails.append('order mismatch')
        Sv = S | G.Nall
        for gd in kids:
            ld = (gd - kk) % 6
            tree.append((depth + 1, gd))
            ct = G.entry(Sv, ld)
            if ct not in types: fails.append('child type missing')
            o = visit(add(v, D[gd]), gd, ct, depth + 1)
            if ct in types and o not in types[ct]: fails.append('exit missing')
            Sv |= G.backmap(o, ld)
            if not frame_to_global(Sv, v, kk) <= tested: fails.append('state after child not subset of tested')
        return G.restrict(Sv)
    visit(r, None, G.O, 0)
    return tuple(tree), fails

t0 = time.time()
from collections import defaultdict
seen = defaultdict(set)
nf = 0; npairs = defaultdict(int)
for P in polys:
    n = len(P)
    for r in P:
        tree, fails = check(P, r)
        npairs[n] += 1
        if fails:
            nf += 1
            if nf < 5: print('FAIL', sorted(P), r, fails)
        # decode the tree: positions from direction labels via a stack
        pos = [(0, 0)]; stack = [(0, 0)]
        for depth, gd in tree:
            del stack[depth:]
            c = add(stack[-1], D[gd]); stack.append(c); pos.append(c)
        Pt = frozenset((c[0] - r[0], c[1] - r[1]) for c in P)
        if frozenset(pos) != Pt or len(pos) != n: nf += 1; print('DECODE FAIL', sorted(P), r)
        seen[n].add(tree)
for n in range(1, NMAX + 1):
    print(f"n={n}: (P,root) pairs={npairs[n]} = n*A(n)={n*A[n]}: {npairs[n]==n*A[n]}; distinct trees={len(seen[n])}")
print(f"failures: {nf}   ({time.time()-t0:.1f}s)")
