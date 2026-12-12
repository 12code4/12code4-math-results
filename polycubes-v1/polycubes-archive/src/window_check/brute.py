"""Task 1: brute-force validity check of the window lemma and window rule.

Enumerates all fixed polycubes (translation classes) up to size N in Z^d,
runs the canonical BFS on each, and checks
 (a) every child x+z of every non-root x avoids P(x) and its neighbours;
 (b) every cell of P(x) was processed before x.
Independent of src/window/.
"""
import sys
import time
from common import dirs, add, window_allowed


def normalize(cells):
    m = [min(c[i] for c in cells) for i in range(len(next(iter(cells))))]
    return frozenset(tuple(c[i] - m[i] for i in range(len(m))) for c in cells)


def enumerate_animals(d, N):
    D = dirs(d)
    level = {frozenset([tuple([0] * d)])}
    out = {1: level}
    for n in range(2, N + 1):
        nxt = set()
        for A in level:
            nb = set()
            for c in A:
                for z in D:
                    y = add(c, z)
                    if y not in A:
                        nb.add(y)
            for y in nb:
                nxt.add(normalize(A | {y}))
        out[n] = nxt
        level = nxt
    return out


def canonical_bfs(d, A):
    """Returns root, parent dict, ordered children dict, queue order list, process index."""
    D = dirs(d)
    root = min(A)
    decided = {root}
    queue = [root]
    parent = {root: None}
    children = {root: []}
    proc = {}
    k = 0
    while k < len(queue):
        u = queue[k]
        proc[u] = k
        k += 1
        for z in D:
            y = add(u, z)
            if y in decided:
                continue
            decided.add(y)
            if y in A:
                parent[y] = u
                children[u].append(y)
                children[y] = []
                queue.append(y)
    assert len(queue) == len(A)
    return root, parent, children, queue, proc


def window_set(root, parent, children, qpos, x):
    w = parent[x]
    if w is None:
        return None
    v = parent[w]
    if v is None:  # child of root
        return [root] + [c for c in children[root] if qpos[c] < qpos[x]]
    P = [v, w] + list(children[v])
    for c in children[v]:
        for g in children[c]:
            if qpos[g] < qpos[x]:
                P.append(g)
    return P


def check(d, N):
    D = dirs(d)
    t0 = time.time()
    anim = enumerate_animals(d, N)
    counts = [len(anim[n]) for n in range(1, N + 1)]
    viol_a = viol_b = 0
    nodes = 0
    for n in range(1, N + 1):
        for A in anim[n]:
            root, parent, children, queue, proc = canonical_bfs(d, A)
            qpos = {c: i for i, c in enumerate(queue)}
            for x in queue:
                P = window_set(root, parent, children, qpos, x)
                if P is None:
                    continue
                nodes += 1
                # (b) every cell of P processed before x
                for p in P:
                    if not (p in proc and proc[p] < proc[x]):
                        viol_b += 1
                # (a) children of x obey the window rule
                allowed = set(window_allowed(d, x, P))
                for y in children[x]:
                    zi = D.index(tuple(a - b for a, b in zip(y, x)))
                    if zi not in allowed:
                        viol_a += 1
    return counts, viol_a, viol_b, nodes, time.time() - t0


if __name__ == "__main__":
    d = int(sys.argv[1]); N = int(sys.argv[2])
    counts, va, vb, nodes, dt = check(d, N)
    print(f"d={d} N={N} counts={counts} total={sum(counts)} nonroot_nodes_checked={nodes} "
          f"violations_rule(a)={va} violations_lemma(b)={vb} time={dt:.1f}s")
