"""Second, independent branch and bound for Lemma K5''' (paper v2, rowsG3.tex l.611-623):
    every 5-antichain W (no element divides another) has F(W) = max(W) * E(W) >= q,  q = 109/25,
where E(W) is the natural density of the integers divisible by some element of W.

Written from the mathematical statements (chain rule, Harris / Heilbronn-Rohrbach, pair facts, Lemma BB as
stated in the Theorem 12 note), NOT from the lab's bbK.py.  Exact rational arithmetic (fractions.Fraction).

Notation.  W = {w_0 < ... < w_4}, x_i = w_4 / w_i (so x_0 > ... > x_4 = 1).
 (CR)  F(W) = sum_i x_i f_i,  f_i = density of t with b_ij not dividing t for all j > i,
       b_ij = w_j / gcd(w_i, w_j) = numerator of the reduced fraction w_j / w_i = x_i / x_j.
 (P)   antichain: w_j/w_i = beta/alpha reduced with alpha >= 2, beta > alpha; so b_ij = beta >= 3 and
       x_i (1 - 1/b_ij) >= x_j  (since x_i/x_j = beta/alpha >= beta/(beta-1)).
 (H)   Harris: f(A u B) >= f(A) f(B); f({b}) = 1 - 1/b.
Search.  Pairs (i<j) are processed in a fixed order.  At an unprocessed pair whose endpoints lie in different
linked components we branch: one child per reduced beta/alpha with 2 <= alpha < beta <= B (link the components
with w_j/w_i = beta/alpha), plus one child '*' (beta > B, components stay apart).  A pair whose endpoints are
already linked has a forced exact ratio (no branching).  Every antichain follows exactly one root-to-leaf path.
Feasibility (necessary conditions of an actual antichain): every pair inside one component has ratio
w_j/w_i > 1 with reduced denominator >= 2; a '*' pair inside a component has numerator > B; the difference
system x_i >= x_j (i<j) with x_4 = 1 is solvable.
Bound at a node (valid lower bound for F of every antichain of the node):
   for i with all j > i in i's component:  x_i * f(known b_ij)   (exact);
   otherwise, U_i = {j > i in other components}, c_j = B/(B+1) for '*' pairs, 2/3 for unprocessed pairs:
       f(known) * max_{j* in U_i} [ prod_{j in U_i, j != j*} c_j * max(c_j* x_i, x_j*) ];
   evaluated at the least solution x of the difference constraints (the expression is nondecreasing in x).
A leaf with bound < q is reported UNRESOLVED (with its data); the lemma follows iff there is none.
usage: python3 bb5_second.py B qnum qden [order]
"""
import sys, time
from fractions import Fraction as Fr
from math import gcd
from itertools import combinations

K = 5

def lcm(a, b):
    return a // gcd(a, b) * b

def avoid_density(mods):
    """exact density of integers divisible by none of mods (inclusion-exclusion)."""
    mods = sorted(set(mods))
    # drop moduli that are multiples of another (they don't change the avoid set)
    red = [m for m in mods if not any(o != m and m % o == 0 for o in mods)]
    tot = Fr(0)
    for r in range(len(red) + 1):
        for S in combinations(red, r):
            L = 1
            for m in S:
                L = lcm(L, m)
            tot += Fr((-1) ** r, L)
    return tot

_fcache = {}
def fcached(mods):
    key = tuple(sorted(mods))
    v = _fcache.get(key)
    if v is None:
        v = avoid_density(key); _fcache[key] = v
    return v

class Node:
    __slots__ = ('comp', 'rho', 'star', 'pos')
    # comp[i]: component label; rho[i]: x-value of i relative to its component scalar (x_i = s_comp * rho[i]);
    # the component containing index 4 has scalar 1 and rho[4] = 1.  star: set of pairs marked '*'.
    def __init__(self, comp, rho, star, pos):
        self.comp, self.rho, self.star, self.pos = comp, rho, star, pos

def feasible_and_least(node, B):
    comp, rho = node.comp, node.rho
    # inside-component checks
    for i in range(K):
        for j in range(i + 1, K):
            if comp[i] == comp[j]:
                r = rho[i] / rho[j]          # = x_i/x_j = w_j/w_i
                if r <= 1 or r.denominator < 2:
                    return None
                if (i, j) in node.star and r.numerator <= B:
                    return None
    # least solution of x_i >= x_j (i<j), x on comp of 4 fixed
    labels = sorted(set(comp))
    fixed = comp[4]
    s = {L: Fr(0) for L in labels}
    s[fixed] = Fr(1)
    for it in range(len(labels) + 2):
        changed = False
        for i in range(K):
            for j in range(i + 1, K):
                ci, cj = comp[i], comp[j]
                if ci == cj:
                    continue
                need = s[cj] * rho[j] / rho[i]
                if s[ci] < need:
                    if ci == fixed:
                        return None       # would require x_4-component scalar > 1
                    s[ci] = need; changed = True
        if not changed:
            return [s[comp[i]] * rho[i] for i in range(K)]
    return None                            # positive cycle: infeasible

def bound(node, x, B):
    comp, rho = node.comp, node.rho
    cstar = Fr(B, B + 1); cun = Fr(2, 3)
    total = Fr(0)
    for i in range(K):
        known = []; U = []
        for j in range(i + 1, K):
            if comp[i] == comp[j]:
                known.append((rho[i] / rho[j]).numerator)
            else:
                U.append((j, cstar if (i, j) in node.star else cun))
        fk = fcached(known)
        if not U:
            total += x[i] * fk
        else:
            best = None
            for (js, cjs) in U:
                prod = Fr(1)
                for (j, cj) in U:
                    if j != js:
                        prod *= cj
                val = prod * max(cjs * x[i], x[js])
                if best is None or val > best:
                    best = val
            total += fk * best
    return total

def fracs(B):
    out = []
    for beta in range(3, B + 1):
        for alpha in range(2, beta):
            if gcd(alpha, beta) == 1:
                out.append(Fr(beta, alpha))
    return out

def main():
    B = int(sys.argv[1]); q = Fr(int(sys.argv[2]), int(sys.argv[3]))
    order_name = sys.argv[4] if len(sys.argv) > 4 else 'top'
    if order_name == 'top':     # pairs with the largest element first, then downward
        order = [(3, 4), (2, 4), (1, 4), (0, 4), (2, 3), (1, 3), (0, 3), (1, 2), (0, 2), (0, 1)]
    elif order_name == 'adj':   # adjacent pairs first
        order = [(3, 4), (2, 3), (1, 2), (0, 1), (2, 4), (1, 3), (0, 2), (1, 4), (0, 3), (0, 4)]
    else:
        raise SystemExit('order')
    FR = fracs(B)
    stats = dict(nodes=0, infeasible=0, pruned=0, branched=0, forced=0, unresolved=0)
    unresolved = []
    minleaf = [None]
    t0 = time.time()

    def merge(node, i, j, ratio):
        # link component of j into component of i with w_j/w_i = ratio, i.e. x_j = x_i / ratio
        comp, rho = list(node.comp), list(node.rho)
        ci, cj = comp[i], comp[j]
        scale = rho[i] / ratio / rho[j]   # new rho for members of cj: rho_k * scale
        for k in range(K):
            if comp[k] == cj:
                comp[k] = ci; rho[k] = rho[k] * scale
        if comp[4] == ci:                 # renormalise so that rho[4] = 1 (scalar 1)
            f = rho[4]
            rho = [r / f if comp[k] == ci else r for k, r in enumerate(rho)]
        return Node(comp, rho, node.star, node.pos + 1)

    def dfs(node):
        stats['nodes'] += 1
        x = feasible_and_least(node, B)
        if x is None:
            stats['infeasible'] += 1; return
        bd = bound(node, x, B)
        if bd >= q:
            stats['pruned'] += 1; return
        # skip pairs already linked (forced ratios, checked in feasibility)
        pos = node.pos
        while pos < len(order) and node.comp[order[pos][0]] == node.comp[order[pos][1]]:
            pos += 1; stats['forced'] += 1
        if pos == len(order):
            stats['unresolved'] += 1
            if minleaf[0] is None or bd < minleaf[0]:
                minleaf[0] = bd
            if len(unresolved) < 50:
                unresolved.append((bd, list(node.comp), [str(r) for r in node.rho], sorted(node.star)))
            return
        stats['branched'] += 1
        i, j = order[pos]
        base = Node(node.comp, node.rho, node.star, pos)
        for r in FR:
            dfs(merge(base, i, j, r))
        dfs(Node(node.comp, node.rho, node.star | {(i, j)}, pos + 1))

    root = Node(list(range(K)), [Fr(1)] * K, frozenset(), 0)
    dfs(root)
    dt = time.time() - t0
    print(f"B={B} q={q} order={order_name} fractions={len(FR)}")
    print("stats:", stats)
    print(f"unresolved leaves: {stats['unresolved']}" + (f", least bound {minleaf[0]} = {float(minleaf[0]):.6f}" if minleaf[0] is not None else ""))
    for u in unresolved[:20]:
        print("  UNRESOLVED", u[0], float(u[0]), "comp", u[1], "rho", u[2], "star", u[3])
    print(f"runtime_s={dt:.1f}")

if __name__ == '__main__':
    sys.setrecursionlimit(10000)
    main()
