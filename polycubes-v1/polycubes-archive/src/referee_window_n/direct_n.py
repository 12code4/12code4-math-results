"""Type-free count of N-grammar trees by simulating the BFS process on the tree itself.
usage: direct_n.py d N"""
import sys, time
sys.setrecursionlimit(10000)


def main(d, N):
    D = []
    for a in range(d):
        for s in (1, -1):
            v = [0] * d; v[a] = s; D.append(tuple(v))
    nd = 2 * d
    counts = [0] * (N + 1)
    pos, par, dirn, ch = [], [], [], []   # per queue index

    def add(a, b):
        return tuple(p + q for p, q in zip(a, b))

    def allowed(k):
        p = par[k]
        if p is None:
            return list(range(nd))
        g = par[p]
        if g is None:
            P = [pos[p]] + [pos[c] for c in ch[p] if c < k]
        else:
            z = dirn[p]
            P = [pos[g], pos[p]] + [pos[c] for c in ch[g]] + [pos[c] for c in ch[p] if c < k]
            for a in ch[g]:
                if a < p and any(dirn[e] == z for e in ch[a]):
                    P.append(add(pos[a], D[z]))
        out = []
        x = pos[k]
        for t in range(nd):
            y = add(x, D[t])
            if all(sum(abs(i - j) for i, j in zip(y, q)) >= 2 for q in P):
                out.append(t)
        return out

    def rec(k):
        n = len(pos)
        if k == n:
            counts[n] += 1
            return
        al = allowed(k)
        room = N - n
        L = len(al)
        for mask in range(1 << L):
            sel = [al[i] for i in range(L) if mask >> i & 1]
            if len(sel) > room:
                continue
            ids = []
            for t in sel:
                ids.append(len(pos))
                pos.append(add(pos[k], D[t])); par.append(k); dirn.append(t); ch.append([])
            ch[k] = ids
            rec(k + 1)
            for _ in sel:
                pos.pop(); par.pop(); dirn.pop(); ch.pop()
            ch[k] = []

    pos.append(tuple([0] * d)); par.append(None); dirn.append(None); ch.append([])
    rec(0)
    return counts[1:]


if __name__ == '__main__':
    d, N = int(sys.argv[1]), int(sys.argv[2])
    t = time.time()
    print(f'direct d={d} n<={N}:', main(d, N), f'({time.time()-t:.0f}s)', flush=True)
