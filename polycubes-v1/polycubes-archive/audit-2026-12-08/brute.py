"""Audit 2026-12-08: brute-force check of the slot-set lemma and of the window / N / N1 rules
on every fixed polycube up to a given size.  Own code (no lab imports).

usage: python3 brute.py d N [order]   (order: 'std' = +e1,-e1,+e2,..., 'rev' = reversed,
                                       'mix' = a scrambled order)
Prints counts a_d(n) found by Redelmeier enumeration and violation counts.
Cross-checks the fast integer implementation of the family rule against grammar.py.
"""
import sys, time, random
sys.path.insert(0, __import__('os').path.dirname(__file__))
import grammar as G

d = int(sys.argv[1]); N = int(sys.argv[2]); order = sys.argv[3] if len(sys.argv) > 3 else 'std'
BASE = 64; OFF = 32
Dt = G.dirs(d)                       # tuple directions, std order (+e1,-e1,...)
perm = list(range(2 * d))
if order == 'rev':
    perm = perm[::-1]
elif order == 'mix':
    random.seed(12345); random.shuffle(perm)
# processing order of directions: Dorder[k] = index into Dt
Dorder = perm
def enc_vec(v):
    return sum(x * BASE ** i for i, x in enumerate(v))
DV = [enc_vec(v) for v in Dt]        # integer displacement of direction index i
NEG = [i ^ 1 for i in range(2 * d)]  # antipode index
UNIT = [BASE ** i for i in range(d)]

def nbhd_set(P):
    s = set()
    for c in P:
        s.add(c)
        for u in UNIT:
            s.add(c + u); s.add(c - u)
    return s

def allowed_int(g, P):
    s = nbhd_set(P)
    m = 0
    for i in range(2 * d):
        if g + DV[i] not in s:
            m |= 1 << i
    return m

def family_allowed_int(u, K, KC, rule):
    """same semantics as grammar.family_allowed, cells absolute (integers). K, KC in
    processing order."""
    out = {}
    E = []
    for pos, y in enumerate(K):
        tprev = []
        for t in KC.get(y, []):
            P = [u, u + DV[y]] + [u + DV[k] for k in K]
            P += [u + DV[y] + DV[tt] for tt in tprev]
            if rule == 'window':
                P += [u + DV[a] + DV[b] for (a, b) in E]
            else:
                prev = K[pos - 1] if pos > 0 else None
                for (a, b) in E:
                    if b == y and (rule == 'N' or a == prev):
                        P.append(u + DV[a] + DV[b])
            out[(y, t)] = allowed_int(u + DV[y] + DV[t], P)
            tprev.append(t)
        for t in KC.get(y, []):
            E.append((y, t))
    return out

# ---- Redelmeier enumeration of fixed polycubes, origin = lexicographically least cell ----
ORIGIN = enc_vec([OFF] * d)
def lexpos(c):
    # True iff cell c (absolute) is lexicographically > origin, comparing coordinate 1 first
    v = []
    x = c
    for i in range(d):
        v.append(x % BASE); x //= BASE
    v = [a - OFF for a in v]
    for a in v:
        if a > 0: return True
        if a < 0: return False
    return False

counts = [0] * (N + 1)
stats = dict(slot=0, window=0, N=0, N1=0, rootrule=0, nodes=0, families=0, xcheck=0, xfail=0)

def bfs_tree(cells):
    S = set(cells)
    root = ORIGIN
    decided = {root}
    parent = {root: None}; pdir = {root: None}; children = {root: []}
    Q = [root]; qi = 0
    while qi < len(Q):
        c = Q[qi]; qi += 1
        for i in Dorder:
            nb = c + DV[i]
            if nb in decided: continue
            decided.add(nb)
            if nb in S:
                parent[nb] = c; pdir[nb] = i; children[nb] = []
                children[c].append(i)
                Q.append(nb)
    assert len(Q) == len(S)
    return Q, parent, pdir, children

def tuple_of(c):
    v = []
    x = c
    for i in range(d):
        v.append(x % BASE - OFF); x //= BASE
    return tuple(v)

xcheck_budget = [3000]
def check(cells):
    Q, parent, pdir, children = bfs_tree(cells)
    root = Q[0]
    # slot lemma
    for v in Q[1:]:
        stats['nodes'] += 1
        e = pdir[v]; p = parent[v]
        excl = {NEG[e]}
        if parent[p] is not None:
            f = pdir[p]
            if f != e: excl.add(NEG[f])
        for h in children[p]:
            if h == e: break
            if h != e and h != NEG[e]: excl.add(h)
        if any(h in excl for h in children[v]):
            stats['slot'] += 1
    # root rule: children of root+y avoid N[{root} u earlier root children]
    K = children[root]
    for pos, y in enumerate(K):
        P = [root] + [root + DV[k] for k in K[:pos]]
        A = allowed_int(root + DV[y], P)
        if any(not (A >> t) & 1 for t in children[root + DV[y]]):
            stats['rootrule'] += 1
    # family rules: every node u is grandparent of its grandchildren
    for u in Q:
        K = children[u]
        if not K: continue
        KC = {y: children[u + DV[y]] for y in K}
        if not any(KC.values()): continue
        stats['families'] += 1
        for rule in ('window', 'N', 'N1'):
            al = family_allowed_int(u, K, KC, rule)
            for (y, t), A in al.items():
                g = u + DV[y] + DV[t]
                if any(not (A >> h) & 1 for h in children[g]):
                    stats[rule] += 1
            if order == 'std' and xcheck_budget[0] > 0:
                # cross-check with the tuple implementation in grammar.py (std order only)
                Kc = sorted(K); assert Kc == K
                ref = G.family_allowed(Dt, rule, K, KC)
                stats['xcheck'] += 1
                if ref != al: stats['xfail'] += 1
        if order == 'std':
            xcheck_budget[0] -= 1

def redelmeier():
    poly = []
    seen = set([ORIGIN])
    def rec(untried, n):
        untried = list(untried)
        while untried:
            c = untried.pop()
            poly.append(c)
            counts[n + 1] += 1
            check(poly)
            if n + 1 < N:
                new = []
                for u in UNIT:
                    for nb in (c + u, c - u):
                        if nb not in seen and lexpos(nb):
                            new.append(nb)
                for nb in new: seen.add(nb)
                rec(untried + new, n + 1)
                for nb in new: seen.discard(nb)
            poly.pop()
    rec([ORIGIN], 0)

t0 = time.time()
redelmeier()
print(f"d={d} N={N} order={order} perm={Dorder}")
print("a_d(n), n=1..N:", counts[1:])
print("stats:", stats, f"time={time.time()-t0:.1f}s")
