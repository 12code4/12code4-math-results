"""Audit: number of slot-grammar trees with n nodes (Lemma valid / Cor count), own code."""
import sys
from itertools import combinations
d, N = int(sys.argv[1]), int(sys.argv[2])
nD = 2 * d
NEG = [i ^ 1 for i in range(nD)]
def perp(a, b): return a // 2 != b // 2
def child_S(e, h, C):
    ex = {NEG[h]}
    if e is not None and h != e: ex.add(NEG[e])
    for hp in C:
        if hp < h and perp(hp, h): ex.add(hp)
    return frozenset(i for i in range(nD) if i not in ex)
root = (None, frozenset(range(nD)))
types = {}; order = []
stack = [root]
while stack:
    t = stack.pop()
    if t in types: continue
    e, S = t
    trans = []
    Sl = sorted(S)
    for k in range(len(Sl) + 1):
        for C in combinations(Sl, k):
            kids = [(h, child_S(e, h, C)) for h in C]
            trans.append(kids)
            for kt in kids:
                if kt not in types: stack.append(kt)
    types[t] = trans
def pmul(a, b):
    c = [0] * (N + 1)
    for i, x in enumerate(a):
        if x:
            for j in range(N + 1 - i): c[i + j] += x * b[j]
    return c
T = {t: [0] * (N + 1) for t in types}
for it in range(N):
    NT = {}
    for t, trans in types.items():
        acc = [0] * (N + 1)
        for kids in trans:
            p = [1] + [0] * N
            for kt in kids: p = pmul(p, T[kt])
            acc = [a + b for a, b in zip(acc, p)]
        NT[t] = [0] + acc[:N]
    T = NT
print(f"d={d}: {len(types)} slot types; grammar-tree counts n=1..{N}: {T[root][1:]}")
