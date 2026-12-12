"""Soundness brute force: canonical BFS on all fixed polycubes in Z^d with <= N cells.
Checks (i) every cell of the N-rule set P(x) is processed before x, (ii) children of x avoid N[P(x)],
(iii) the tree code (child masks in BFS order) is injective. usage: brute_sound.py d N"""
import sys, time


def main(d, N):
    D = []
    for a in range(d):
        for s in (1, -1):
            v = [0] * d; v[a] = s; D.append(tuple(v))
    nd = 2 * d
    add = lambda a, b: tuple(p + q for p, q in zip(a, b))
    l1 = lambda a, b: sum(abs(p - q) for p, q in zip(a, b))

    def norm(cells):
        m = min(cells)  # lex-least cell -> origin
        return frozenset(tuple(c[i] - m[i] for i in range(d)) for c in cells)

    level = {frozenset([tuple([0] * d)])}
    counts = []; viol = 0; nodes = 0; unproc = 0
    for n in range(1, N + 1):
        if n > 1:
            nxt = set()
            for A in level:
                for c in A:
                    for z in D:
                        y = add(c, z)
                        if y not in A:
                            nxt.add(norm(A | {y}))
            level = nxt
        counts.append(len(level))
        codes = set()
        for A in level:
            r = min(A)
            decided = {r}
            queue = [r]; par = {r: None}; dirn = {r: None}; ch = {r: []}
            proc_index = {}
            code = []
            k = 0
            while k < len(queue):
                u = queue[k]
                proc_index[u] = k
                m = 0
                for t in range(nd):
                    y = add(u, D[t])
                    if y not in decided:
                        decided.add(y)
                        if y in A:
                            queue.append(y); par[y] = u; dirn[y] = t; ch[u].append(y); ch[y] = []
                            m |= 1 << t
                code.append(m)
                k += 1
            assert len(queue) == n
            codes.add(tuple(code))
            # check the N-rule at every node (after the full BFS, using queue order)
            qi = {c: i for i, c in enumerate(queue)}
            for x in queue:
                w = par[x]
                if w is None:
                    continue
                v = par[w]
                if v is None:
                    P = [w] + [c for c in ch[w] if qi[c] < qi[x]]
                else:
                    z = dirn[w]
                    P = [v, w] + ch[v] + [c for c in ch[w] if qi[c] < qi[x]]
                    for a in ch[v]:
                        if qi[a] < qi[w] and any(dirn[e] == z for e in ch[a]):
                            P.append(add(a, D[z]))
                for p in P:
                    if not (p in proc_index and proc_index[p] < proc_index[x]):
                        unproc += 1
                for y in ch[x]:
                    nodes += 1
                    if any(l1(y, p) <= 1 for p in P):
                        viol += 1
        assert len(codes) == len(level), 'tree code not injective'
        print(f'  n={n}: {len(level)} polycubes, codes injective, cumulative child-checks {nodes}, violations {viol}, P-not-processed-before-x {unproc}', flush=True)
    return counts, viol, unproc


if __name__ == '__main__':
    d, N = int(sys.argv[1]), int(sys.argv[2])
    t = time.time()
    c, v, u = main(d, N)
    print(f'brute d={d} n<={N}: counts {c}; violations {v}; unprocessed P cells {u} ({time.time()-t:.0f}s)')
