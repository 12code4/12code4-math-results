"""Referee's brute-force check of the window corollary: enumerate all fixed polycubes (Redelmeier) in Z^d up
to N cells, run the canonical BFS (root = lex-least cell, directions (+e1,-e1,...)), and check that each node's
children lie in allowed(x) computed from the tree as in direct.py.  Also checks that the tree map is injective
(distinct animals -> distinct child-set sequences).  Usage: python3 brute_check.py d N"""
import sys, time
d, N = int(sys.argv[1]), int(sys.argv[2])
D = []
for a in range(d):
    for s in (1, -1):
        v = [0]*d; v[a] = s; D.append(tuple(v))
def add(a, b): return tuple(p+q for p, q in zip(a, b))
O = tuple([0]*d)
counts = [0]*(N+1); viol = 0; nodes = 0; codes = set()
def check(A):
    global viol, nodes
    Aset = set(A); r = min(Aset)
    decided = {r}; queue = [r]; par = {r: None}; kids = {}; qi = 0
    while qi < len(queue):
        u = queue[qi]; kids[u] = []
        for z, e in enumerate(D):
            c = add(u, e)
            if c not in decided:
                decided.add(c)
                if c in Aset: kids[u].append((z, c)); par[c] = u; queue.append(c)
        qi += 1
    idx = {c: i for i, c in enumerate(queue)}
    code = []
    for x in queue:
        nodes += 1
        code.append(tuple(z for z, _ in kids[x]))
        w = par[x]
        if w is None: continue
        v = par[w]
        if v is None:
            P = [w] + [c for _, c in kids[w] if idx[c] < idx[x]]
        else:
            P = [v, w] + [c for _, c in kids[v]]
            for _, c in kids[v]:
                P += [g for _, g in kids[c] if idx[g] < idx[x]]
        B = set()
        for p in P:
            B.add(p); B.update(add(p, e) for e in D)
        for z, c in kids[x]:
            if c in B: viol += 1
    codes.add(tuple(code))
# Redelmeier enumeration of animals containing O as the lex-least cell (cells > O lexicographically)
def rec(animal, untried, seen):
    while untried:
        c = untried.pop()
        animal.append(c); counts[len(animal)] += 1; check(animal)
        if len(animal) < N:
            new = []
            for e in D:
                nb = add(c, e)
                if nb > O and nb not in seen:
                    new.append(nb)
            for nb in new: seen.add(nb)
            rec(animal, untried[:] + new, seen)
            for nb in new: seen.discard(nb)
        animal.pop()
t = time.time()
rec([], [O], {O})
tot = sum(counts)
print(f"d={d} N={N}: counts {counts[1:]} total {tot}, nodes {nodes}, violations {viol}, distinct codes {len(codes)} (injective: {len(codes)==tot}), {time.time()-t:.1f}s")
