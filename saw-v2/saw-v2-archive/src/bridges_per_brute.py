"""Independent brute-force check for bridges_per.c (periodic lattices with vertex classes).

Depth-first enumeration of bridges from the class representatives v_i, directly from the definition
  h(w_0) < h(w_t) <= h(w_n)  (0 < t <= n),   span W = h(w_n) - h(w_0),
counted by (start class i, span W, end class j, length n).  Irreducible bridges are counted by
definition (no renewal point 0 < k < n, where k is a renewal point iff h(w_t) <= h(w_k) for t <= k and
h(w_t) > h(w_k) for t > k).  The matrix renewal identity
  b_{W}^{ij}(n) = a_{W}^{ij}(n) + sum_{W'<W} sum_k sum_m a_{W'}^{ik}(m) b_{W-W'}^{kj}(n-m)
is checked on the enumerated data, and the transfer-matrix series of bridges_per.c (SER lines) are
compared with the brute-force b.

Usage:
  python bridges_per_brute.py LAT HA HB [--off o0,o1,..] --wmax W --nmax N [--ser FILE]
(The sweep functional of the C code plays no role here.)
"""
import argparse
import sys
from collections import defaultdict


def read_lat(fn):
    with open(fn) as fh:
        tok = fh.read().split()
    it = iter(tok)
    N, C = int(next(it)), int(next(it))
    pos, edges = [], []
    for _ in range(C):
        px, py, d = int(next(it)), int(next(it)), int(next(it))
        pos.append((px, py))
        edges.append([(int(next(it)), int(next(it))) for _ in range(d)])
    cls = {p: c for c, p in enumerate(pos)}
    return N, C, pos, edges, cls


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('lat')
    ap.add_argument('ha', type=int)
    ap.add_argument('hb', type=int)
    ap.add_argument('--off', default=None)
    ap.add_argument('--wmax', type=int, required=True)
    ap.add_argument('--nmax', type=int, required=True)
    ap.add_argument('--ser', default=None)
    a = ap.parse_args()
    N, C, pos, edges, cls = read_lat(a.lat)
    off = [int(t) for t in a.off.split(',')] if a.off else [0] * C

    def cl(v):
        return cls[(v[0] % N, v[1] % N)]

    def h(v):
        return a.ha * v[0] + a.hb * v[1] + off[cl(v)]

    b = defaultdict(int)   # (i, W, j, n) -> count
    ir = defaultdict(int)
    for i in range(C):
        v0 = pos[i]
        h0 = h(v0)
        path = [v0]
        hs = [h0]
        onpath = {v0}

        def is_irreducible():
            n = len(hs) - 1
            # suffix minima of heights
            sufmin = [0] * (n + 2)
            sufmin[n + 1] = float('inf')
            for t in range(n, -1, -1):
                sufmin[t] = min(hs[t], sufmin[t + 1])
            pre = hs[0]
            for k in range(1, n):
                pre = max(pre, hs[k])
                if pre == hs[k] and sufmin[k + 1] > hs[k]:
                    return False
            return True

        def dfs(runmax):
            v = path[-1]
            n = len(path) - 1
            if n >= 1 and hs[-1] >= runmax:
                W = hs[-1] - h0
                key = (i, W, cl(v), n)
                b[key] += 1
                if is_irreducible():
                    ir[key] += 1
            if n == a.nmax:
                return
            for (dx, dy) in edges[cl(v)]:
                w = (v[0] + dx, v[1] + dy)
                if w in onpath:
                    continue
                hw = h(w)
                if hw <= h0 or hw > h0 + a.wmax:
                    continue
                path.append(w); hs.append(hw); onpath.add(w)
                dfs(max(runmax, hw))
                path.pop(); hs.pop(); onpath.discard(w)

        dfs(h0)

    # renewal identity
    bad = 0
    for (i, W, j, n), val in b.items():
        s = ir.get((i, W, j, n), 0)
        for (i2, W1, k, m), av in ir.items():
            if i2 != i or W1 >= W or m >= n:
                continue
            s += av * b.get((k, W - W1, j, n - m), 0)
        if s != val:
            bad += 1
            if bad < 10:
                print('RENEWAL MISMATCH', i, W, j, n, val, s)
    print(f'# brute: {len(b)} nonzero (i,W,j,n) cells, renewal identity: {"ALL OK" if bad == 0 else f"{bad} MISMATCHES"}')
    if a.ser:
        ser = {}
        with open(a.ser) as fh:
            for line in fh:
                if line.startswith('SER '):
                    t = line.split()
                    i, W, j = int(t[1]), int(t[2]), int(t[3])
                    for n, c in enumerate(t[4:]):
                        ser[(i, W, j, n)] = int(c)
        mism = 0
        checked = 0
        for i in range(C):
            for W in range(1, a.wmax + 1):
                for j in range(C):
                    for n in range(1, a.nmax + 1):
                        x, y = b.get((i, W, j, n), 0), ser.get((i, W, j, n), 0)
                        checked += 1
                        if x != y:
                            mism += 1
                            if mism < 10:
                                print('SERIES MISMATCH', i, W, j, n, 'brute', x, 'tm', y)
        print(f'# TM series vs brute force: {checked} cells, {"ALL OK" if mism == 0 else f"{mism} MISMATCHES"}')
        sys.exit(1 if mism or bad else 0)
    sys.exit(1 if bad else 0)


if __name__ == '__main__':
    main()
