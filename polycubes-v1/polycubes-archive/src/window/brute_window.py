"""Brute-force validation of window.py: for every fixed polycube up to size N in Z^d, run the canonical BFS
and check (1) every node's child set lies in the window slot set, (2) every excluded direction z of a node x
(z not the parent) points to a cell that was really decided before x was processed (soundness, rule by rule).
Usage: python3 brute_window.py d N [kind]"""
import sys
from window import Geo, root_state, children, bits
d = int(sys.argv[1]); N = int(sys.argv[2]); kind = sys.argv[3] if len(sys.argv) > 3 else 'A'
G = Geo(d, kind); D = G.vec
def add(a, b): return tuple(x+y for x, y in zip(a, b))
def animals(N):
    origin = tuple([0]*d); out = []
    def rec(animal, untried, seen):
        while untried:
            c = untried.pop(); animal.append(c); out.append(frozenset(animal))
            if len(animal) < N:
                new = [add(c, u) for u in D if add(c, u) > origin and add(c, u) not in seen]
                for nb in new: seen.add(nb)
                rec(animal, list(untried)+new, seen)
                for nb in new: seen.discard(nb)
            animal.pop()
    rec([], [origin], {origin}); return out
A_all = animals(N)
cnt = [0]*(N+1)
for A in A_all: cnt[len(A)] += 1
print("counts", cnt[1:], flush=True)
viol = 0; unsound = 0; nodes = 0; old_excess = 0
for A in A_all:
    root = min(A)
    dtime = {root: -1}; parent = {root: None}; kids = {}; queue = [root]; qi = 0
    while qi < len(queue):
        v = queue[qi]
        ch = []
        for z, u in enumerate(D):
            nb = add(v, u)
            if nb not in dtime:
                dtime[nb] = qi
                if nb in A: ch.append(z); parent[nb] = v; queue.append(nb)
        kids[v] = ch; qi += 1
    pos = {c: i for i, c in enumerate(queue)}
    state = {root: root_state(G)}
    for w in queue:
        S, ex = state[w]
        C = 0
        for z in kids[w]: C |= 1 << z
        nodes += 1
        if C & ~S: viol += 1
        # soundness of every exclusion of w's slot set
        for z in range(G.n):
            if not (S >> z & 1):
                nb = add(w, D[z])
                if parent[w] is not None and nb == parent[w]: continue
                if w == root: continue
                if not (nb in dtime and dtime[nb] < pos[w]): unsound += 1
        if C & ~S: continue
        Csets = [0]*len(kids[w])
        for j, z in enumerate(kids[w]):
            c = add(w, D[z])
            for t in kids[c]: Csets[j] |= 1 << t
        for z, st in zip(kids[w], children(G, (S, ex), C, Csets)):
            state[add(w, D[z])] = st
print(f"d={d} N={N} kind={kind}: animals={len(A_all)} nodes={nodes} violations={viol} unsound_exclusions={unsound}")
