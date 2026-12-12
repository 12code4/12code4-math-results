"""referee_tri.py -- independent check of the triangular-lattice bridge transfer matrix
(bridges_tri.{py,c}).  Imports nothing from bridges_tri / bridges_tm.

Written from the definitions, with a different cut and a different connectivity mechanism:
  * full-ROW transfer matrix; the state is the set of 2L-1 edges between row y and row y+1
    (vertical edge at column j = slot 2j, diagonal (j,y)-(j+1,y+1) = slot 2j+1), not the
    frontier vertices; no X label is needed because a whole row is filled at once;
  * all horizontal / up / diagonal edge choices of a row are enumerated column by column with only
    the degree filter (deg <= 2; deg 1 only for the start in column 0 or the end in column L-1);
  * connectivity by union-find (loops = redundant unions); no parenthesis encoding, no planarity;
    labels: 0 none, -1 strand to the start, -2 strand to the end, k >= 1 arc id (canonical).
B_l(x) = 2 * sum over rows of completed weight (two stubs), evaluated in floats until the row
ratio tail is < 1e-15 relative (a cross-check, not a certificate).

  python referee_tri.py series LMAX NMAX     row-TM b_{n,l} vs own DFS (definition)
  python referee_tri.py point LMAX XHEX      B_l(x) for l = 2..LMAX (compare with bridges_tri.c)
"""
import sys
import time


def dfs_counts(lmax, nmax):
    b = [[0] * (nmax + 1) for _ in range(lmax + 1)]
    a = [[0] * (nmax + 1) for _ in range(lmax + 1)]
    path = [(0, 0)]
    vis = {(0, 0)}

    def is_bridge(seg):
        x0, xe = seg[0][0], seg[-1][0]
        return all(x0 < p[0] <= xe for p in seg[1:])

    def irreducible(p):
        return not any(is_bridge(p[:j + 1]) and is_bridge(p[j:]) for j in range(1, len(p) - 1))

    def rec():
        n = len(path) - 1
        x, y = path[-1]
        if n >= 1 and all(q[0] <= x for q in path) and x <= lmax:
            b[x][n] += 1
            if irreducible(path):
                a[x][n] += 1
        if n == nmax:
            return
        for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1), (1, 1), (-1, -1)):
            q = (x + dx, y + dy)
            if q[0] < 1 or q[0] > lmax or q in vis:
                continue
            vis.add(q); path.append(q)
            rec()
            path.pop(); vis.discard(q)

    rec()
    return b, a


class UF:
    def __init__(self):
        self.p = {}

    def find(self, u):
        self.p.setdefault(u, u)
        while self.p[u] != u:
            self.p[u] = self.p[self.p[u]]
            u = self.p[u]
        return u

    def union(self, u, v):
        ru, rv = self.find(u), self.find(v)
        if ru == rv:
            return False
        self.p[ru] = rv
        return True


def row_moves(state, L):
    """All fillings of one row above the edge state.  Returns list of (newstate or None, k)."""
    hasS0, hasE0 = -1 in state, -2 in state
    inc = [(1 if state[2 * j] else 0) + (1 if j > 0 and state[2 * j - 1] else 0) for j in range(L)]
    out = []
    h = [0] * L
    u = [0] * L
    g = [0] * L

    def finish():
        occ = [inc[j] + u[j] + g[j] + h[j] + (h[j - 1] if j else 0) for j in range(L)]
        start = 0 if occ[0] == 1 else None
        end = L - 1 if occ[L - 1] == 1 else None
        if (start is not None and hasS0) or (end is not None and hasE0):
            return
        uf = UF()
        for j in range(L):
            if occ[j]:
                uf.find(('v', j))
            for sl in ([2 * j] + ([2 * j - 1] if j > 0 else [])):
                if state[sl] and not uf.union(('v', j), ('lab', state[sl])):
                    return
        for j in range(L - 1):
            if h[j] and not uf.union(('v', j), ('v', j + 1)):
                return
        comps = {}
        for j in range(L):
            if not occ[j]:
                continue
            c = comps.setdefault(uf.find(('v', j)), {'S': 0, 'E': 0, 'up': []})
            if u[j]:
                c['up'].append(2 * j)
            if g[j]:
                c['up'].append(2 * j + 1)
            c['S'] += (j == start) + sum(1 for sl in ([2 * j] + ([2 * j - 1] if j > 0 else [])) if state[sl] == -1)
            c['E'] += (j == end) + sum(1 for sl in ([2 * j] + ([2 * j - 1] if j > 0 else [])) if state[sl] == -2)
        k = sum(1 for o in occ if o)
        new = [0] * (2 * L - 1)
        complete = False
        for c in comps.values():
            # an incoming strand label is counted on both of its row vertices if both ends land here;
            # S/E strands have one end only, so the counts are exact
            nup, S, E = len(c['up']), c['S'], c['E']
            if S > 1 or E > 1:
                return
            if nup + S + E != 2:
                return
            if S and E:
                complete = True
            elif S:
                new[c['up'][0]] = -1
            elif E:
                new[c['up'][0]] = -2
            else:
                new[c['up'][0]] = new[c['up'][1]] = ('arc', id(c))
        if complete:
            if len(comps) == 1:
                out.append((None, k))
            return
        ids, canon = {}, []
        for v in new:
            if isinstance(v, tuple):
                if v not in ids:
                    ids[v] = len(ids) + 1
                canon.append(ids[v])
            else:
                canon.append(v)
        out.append((tuple(canon), k))

    def col(j):
        hl = h[j - 1] if j else 0
        for hj in ((0, 1) if j < L - 1 else (0,)):
            for uj in (0, 1):
                for gj in ((0, 1) if j < L - 1 else (0,)):
                    d = inc[j] + hl + hj + uj + gj
                    if d > 2 or (d == 1 and j not in (0, L - 1)):
                        continue
                    h[j], u[j], g[j] = hj, uj, gj
                    if j == L - 1:
                        finish()
                    else:
                        col(j + 1)
        h[j] = u[j] = g[j] = 0

    col(0)
    return out


class RowTM:
    def __init__(self, L):
        self.L = L
        zero = (0,) * (2 * L - 1)
        self.index = {zero: 0}
        self.states = [zero]
        self.trans = []
        i = 0
        while i < len(self.states):
            mv = []
            for s2, k in row_moves(self.states[i], L):
                if s2 is None:
                    mv.append((-1, k))
                    continue
                if s2 == zero:
                    assert i == 0 and k == 0
                    continue                       # lowest row occupied
                if s2 not in self.index:
                    self.index[s2] = len(self.states)
                    self.states.append(s2)
                mv.append((self.index[s2], k))
            self.trans.append(mv)
            i += 1

    def series(self, N):
        f = {0: [1] + [0] * N}
        b = [0] * (N + 1)
        for _ in range(N + 1):
            g = {}
            for s, poly in f.items():
                for d, k in self.trans[s]:
                    tgt = b if d < 0 else g.setdefault(d, [0] * (N + 1))
                    m = 2 if d < 0 else 1
                    for n in range(N + 1 - k):
                        if poly[n]:
                            tgt[n + k] += m * poly[n]
            f = {s: p for s, p in g.items() if any(p)}
            if not f:
                break
        return b

    def point(self, x, maxrows=20000):
        xs = [x ** k for k in range(self.L + 1)]
        f = {0: 1.0}
        P = 0.0
        for R in range(maxrows):
            g, c = {}, 0.0
            for s, v in f.items():
                for d, k in self.trans[s]:
                    w = xs[k] * v
                    if d < 0:
                        c += 2 * w
                    else:
                        g[d] = g.get(d, 0.0) + w
            P += c
            if R > 3 and f:
                th = max(g.get(s, 0.0) / v for s, v in f.items() if v > 0)
                if th < 1 and c * th / (1 - th) < 1e-15 * P:
                    return P, R + 1
            f = g
        raise RuntimeError('no convergence')


def main():
    mode = sys.argv[1]
    t0 = time.time()
    if mode == 'series':
        lmax, nmax = int(sys.argv[2]), int(sys.argv[3])
        b, a = dfs_counts(lmax, nmax)
        ok = b[1][1:] == [2] + [4] * (nmax - 1)
        ser = {1: [0, 2] + [4] * (nmax - 1)}
        for l in range(2, lmax + 1):
            tm = RowTM(l)
            ser[l] = tm.series(nmax)
            e = ser[l][1:] == b[l][1:]
            ok &= e
            print(f"l={l}: row states {len(tm.states)}; b (row TM) == b (DFS) {e}  {ser[l][1:9]}...", flush=True)
        # irreducible via (R) vs DFS by definition
        A = {}
        for l in range(1, lmax + 1):
            s = list(ser[l])
            for k in range(1, l):
                for n in range(nmax + 1):
                    s[n] -= sum(A[l - k][i] * ser[k][n - i] for i in range(n + 1))
            A[l] = s
            ok &= s[1:] == a[l][1:]
        print(f"REFEREE-TRI series l<={lmax} n<={nmax}: {'ALL OK' if ok else 'MISMATCH'} ({time.time() - t0:.1f}s)")
    elif mode == 'point':
        lmax, x = int(sys.argv[2]), float.fromhex(sys.argv[3])
        for l in range(2, lmax + 1):
            tm = RowTM(l)
            v, rows = tm.point(x)
            print(f"REFPOINT {l} {v.hex()} {v:.16e} rows={rows} states={len(tm.states)} ({time.time() - t0:.1f}s)",
                  flush=True)


if __name__ == '__main__':
    main()
