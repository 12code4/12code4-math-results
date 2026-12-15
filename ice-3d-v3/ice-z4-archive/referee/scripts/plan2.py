"""Greedy + randomized restarts edge-order planner (sizes only)."""
import math, random, sys
sys.path.insert(0, '.')
from lib import quotient_graph
from plan import radix, profile, cost, D
n, E, _ = quotient_graph([[19, 0, 0], [3, 1, 0], [7, 0, 1]])
L = [math.log2(radix(r)) for r in range(D + 1)]
def greedy(rng, noise):
    r = [0] * n; left = set(range(len(E))); order = []
    while left:
        best = None
        for k in left:
            u, v = E[k]
            dl = (L[r[u] + 1] - L[r[u]]) + (L[r[v] + 1] - L[r[v]])
            key = dl - 0.01 * (r[u] + r[v]) + noise * rng.random()
            if best is None or key < best[0]: best = (key, k)
        k = best[1]; left.remove(k); order.append(k)
        for x in E[k]: r[x] += 1
    return order
def AB(order, kA, kB):
    r = [0] * n; first = []; fin = []
    for k in order:
        for x in E[k]:
            if r[x] == 0: first.append(x)
            r[x] += 1
            if r[x] == D: fin.append(x)
    return first[n - kA:] if kA else [], fin[:kB]
def cost_AB(order, A, B):
    r = [0] * n
    lg = [0.0 if s in A else 1.0 for s in range(n)]
    cur = sum(lg); sizes = []
    for k in order:
        for x in E[k]:
            r[x] += 1
            new = 0.0 if (r[x] == D and x in B) else L[r[x]]
            cur += new - lg[x]; lg[x] = new
        sizes.append(cur)
    return max(sizes), sum(2 ** s for s in sizes)
rng = random.Random(7)
res = []
for t in range(400):
    o = greedy(rng, 0.0 if t == 0 else 0.3)
    p, w = cost_AB(o, set(), set())
    res.append((p, w, o))
res.sort(key=lambda x: (x[0], x[1]))
for p, w, o in res[:3]:
    print("peak 2^%.2f work %.3g" % (p, w))
best = res[0][2]
for kA in range(0, 4):
    for kB in range(0, 5):
        A, B = AB(best, kA, kB)
        p, w = cost_AB(best, set(A), set(B))
        print("kA=%d kB=%d A=%s B=%s peak %.3g elems, work/run %.3g, total %.3g" % (kA, kB, A, B, 2 ** p, w, w * 2 ** (kA + kB)))
open('order19.txt', 'w').write(' '.join(map(str, best)) + '\n')
