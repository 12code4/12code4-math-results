"""Technique-scout prototype (2026-10-15): the *orthogonal* transfer matrix for Kesten's
irreducible bridges.  Adds a rigorous lower bound on the thrown-away tail
sum_{l > L} A_l(x) of the span-L Kesten criterion by counting irreducible bridges of
ANY span l > L whose vertical extent is at most H rows.

Why this is new relative to bridges_tm.{py,c}: those transfer matrices have width = span
and run along the (unbounded) height; every A_l, l <= L, is exact.  Here the transfer
matrix has width = H (height) and runs along the span, column by column, so all spans
l > L come out of one sweep.  Irreducibility is local in this direction:

  Lemma 1 (bridges_tm.py, notes/lower-bound-opus.md): a bridge of span l is irreducible
  iff every interior cut x = k + 1/2 (1 <= k <= l-1) is crossed >= 3 times,

and the number of crossings of the cut is exactly the number of occupied horizontal
slots in the column-TM state.  So irreducibility = "drop states with < 3 arms".

Criterion (Theorem T, scout note): if  sum_{l<=L} A_l(x) + sum_{L<l<=lmax} A_l^{(<=H)}(x) >= 1
then mu >= 1/x.  Proof: A_l^{(<=H)} <= A_l termwise and Kesten's Theorem 1 holds for
any partial sum of sum_l A_l (all terms are >= 0).

Counting up to vertical translation: the TM sums over all start rows y0 in a strip of H
rows, so a bridge occupying e rows is counted (H - e + 1) times; hence the number of
distinct bridges with extent <= H rows is  S_H - S_{H-1}  (both computed by the TM).

Conventions as in bridges_tm.py (Jensen 2004): v_0 alone in column 0, first step +x,
weight x per vertex in columns 1..l (= number of steps).

Usage:
  python bridges_height.py --check 5 14     # TM series vs DFS (extent <= H rows), H = 2..5
  python bridges_height.py --tail 8 8 60    # tail at L = 8 with H = 8, spans up to 60
Pure Python, for small H only.
"""

import argparse
import math
import sys
import time

import numpy as np

EMPTY, OPEN, CLOSE, SS, EE = 0, 1, 2, 3, 4
DONE = 'DONE'


def _partner(t, i):
    """Index of the partner of the arc end at slot i ('(' searches up, ')' searches down)."""
    lab = t[i]
    depth = 0
    if lab == OPEN:
        for j in range(i + 1, len(t)):
            if t[j] == OPEN:
                depth += 1
            elif t[j] == CLOSE:
                if depth == 0:
                    return j
                depth -= 1
    else:
        for j in range(i - 1, -1, -1):
            if t[j] == CLOSE:
                depth += 1
            elif t[j] == OPEN:
                if depth == 0:
                    return j
                depth -= 1
    raise ValueError(f"unmatched {t} {i}")


def cell_moves(cut, y, H, final):
    """All (new_cut, occupied) for processing cell y; cut has H+1 slots, cell uses (y, y+1)
    = (down, left) and writes (right, up) to (y, y+1).  new_cut may be DONE."""
    a, b = cut[y], cut[y + 1]
    top = (y == H - 1)
    out = []

    def put(r, u, base=None):
        if final and r != EMPTY:
            return
        if top and u != EMPTY:
            return
        t = list(cut if base is None else base)
        t[y], t[y + 1] = r, u
        out.append((tuple(t), 1))

    if a == EMPTY and b == EMPTY:
        out.append((cut, 0))                           # empty cell
        if not final:
            put(OPEN, CLOSE)                           # new arc: right + up
        elif EE not in cut:
            put(EMPTY, EE)                             # the end vertex, edge up
        return out
    if a == EMPTY or b == EMPTY:
        t = a if a != EMPTY else b
        put(t, EMPTY)                                  # continue right
        put(EMPTY, t)                                  # continue up
        if final and EE not in cut:                    # terminate here: the end vertex
            base = list(cut)
            base[y] = base[y + 1] = EMPTY
            if t == SS:
                if all(v == EMPTY for v in base):
                    out.append((DONE, 1))
            elif t in (OPEN, CLOSE):
                j = _partner(cut, y if a != EMPTY else y + 1)
                base[j] = EE
                out.append((tuple(base), 1))
        return out
    # both occupied: join them
    base = list(cut)
    base[y] = base[y + 1] = EMPTY
    if a == OPEN and b == CLOSE:
        return out                                     # closes a loop
    if {a, b} == {SS, EE}:
        if all(v == EMPTY for v in base):
            out.append((DONE, 1))
        return out
    if a in (SS, EE) or b in (SS, EE):
        lab = a if a in (SS, EE) else b
        i = y + 1 if a in (SS, EE) else y
        j = _partner(cut, i)
        base[j] = lab
        out.append((tuple(base), 1))
        return out
    if a == CLOSE and b == OPEN:
        out.append((tuple(base), 1))
        return out
    if a == OPEN and b == OPEN:
        ja, jb = _partner(cut, y), _partner(cut, y + 1)
        base[jb] = OPEN                               # inner partner becomes the lower end
        out.append((tuple(base), 1))
        return out
    if a == CLOSE and b == CLOSE:
        ja, jb = _partner(cut, y), _partner(cut, y + 1)
        base[ja] = CLOSE
        out.append((tuple(base), 1))
        return out
    raise AssertionError((cut, y, a, b))


class ColumnTM:
    """Irreducible bridges in a strip of H rows, by span, weights in a ring R.
    mul_x(w) multiplies a weight by x; zero() gives 0; add is +."""

    def __init__(self, H, mul_x, zero, one):
        self.H, self.mul_x, self.zero, self.one = H, mul_x, zero, one
        self.memo = {}

    def column(self, states, final):
        H = self.H
        done = self.zero()
        cur = {}
        for st, w in states.items():
            t = (EMPTY,) + st
            cur[t] = cur.get(t, self.zero()) + w
        for y in range(H):
            nxt = {}
            for t, w in cur.items():
                key = (t, y, final)
                mv = self.memo.get(key)
                if mv is None:
                    mv = cell_moves(t, y, H, final)
                    self.memo[key] = mv
                for t2, occ in mv:
                    w2 = self.mul_x(w) if occ else w
                    if t2 == DONE:
                        done = done + w2
                    else:
                        nxt[t2] = nxt.get(t2, self.zero()) + w2
            cur = nxt
        if final:
            return done
        res = {}
        for t, w in cur.items():
            if t[H] != EMPTY:
                continue
            st = t[:H]
            if sum(1 for v in st if v != EMPTY) < 3:  # Lemma 1: irreducible needs >= 3 arms
                continue
            res[st] = res.get(st, self.zero()) + w
        return res

    def by_span(self, lmax, callback=None):
        """Yields (l, S_{H,l}) for l = 1..lmax: sum over start rows of irreducible span-l
        bridges contained in the strip."""
        H = self.H
        states = {}
        for y0 in range(H):
            st = [EMPTY] * H
            st[y0] = SS
            states[tuple(st)] = self.one()
        out = []
        for l in range(1, lmax + 1):
            out.append(self.column(states, final=True))
            if l < lmax:
                states = self.column(states, final=False)
                if callback:
                    callback(l, states)
        return out


# --------------------------------------------------------------------- sparse version
class SparseColumnTM:
    """Same counts as ColumnTM, but every cell is a sparse matrix A_y + x B_y (scipy), built
    once by BFS over all reachable (kink, cut) states; evaluation at many x is then cheap."""

    def __init__(self, H):
        import scipy.sparse as sp
        self.H = H
        # index of column-start states (length-H tuples)
        start = []
        for y0 in range(H):
            st = [EMPTY] * H
            st[y0] = SS
            start.append(tuple(st))
        self.start_states = start
        col_states = {s: i for i, s in enumerate(start)}
        frontier = list(start)
        # BFS over column-start states using non-final columns
        self.nf = None
        layers_nf = [dict() for _ in range(H + 1)]   # layers_nf[y] : cut -> idx (cut before cell y)
        trans_nf = [[] for _ in range(H)]            # (i, j, occ)
        while frontier:
            new = []
            cur = []
            for st in frontier:
                t = (EMPTY,) + st
                if t not in layers_nf[0]:
                    layers_nf[0][t] = len(layers_nf[0])
                    cur.append(t)
            for y in range(H):
                L0, L1 = layers_nf[y], layers_nf[y + 1]
                nxt = []
                for c in cur:                         # cur = cuts of layer y not yet expanded
                    for c2, occ in cell_moves(c, y, H, False):
                        if c2 not in L1:
                            L1[c2] = len(L1)
                            nxt.append(c2)
                        trans_nf[y].append((L0[c], L1[c2], occ))
                cur = nxt
            if True:
                for c in cur:
                    if c[H] != EMPTY:
                        continue
                    s2 = c[:H]
                    if sum(1 for v in s2 if v != EMPTY) < 3:
                        continue
                    if s2 not in col_states:
                        col_states[s2] = len(col_states)
                        new.append(s2)
            frontier = new
        self.col_states = col_states
        n0 = len(col_states)
        # map column-start state -> layer-0 cut index
        self.layers_nf = layers_nf
        rows, cols = [], []
        for s, i in col_states.items():
            t = (EMPTY,) + s
            if t not in layers_nf[0]:
                layers_nf[0][t] = len(layers_nf[0])
            rows.append(i); cols.append(layers_nf[0][t])
        def mat(r, c, v, shape):
            return sp.csr_matrix((v, (r, c)), shape=shape)
        self.P0 = mat(rows, cols, [1.0] * len(rows), (n0, len(layers_nf[0])))
        self.cells_nf = []
        for y in range(H):
            n_in, n_out = len(layers_nf[y]), len(layers_nf[y + 1])
            tr = trans_nf[y]
            A = mat([i for i, j, o in tr if not o], [j for i, j, o in tr if not o],
                    [1.0 for i, j, o in tr if not o], (n_in, n_out))
            B = mat([i for i, j, o in tr if o], [j for i, j, o in tr if o],
                    [1.0 for i, j, o in tr if o], (n_in, n_out))
            self.cells_nf.append((A, B))
        # filter/shift back to column-start states
        r, c = [], []
        for cut, j in layers_nf[H].items():
            if cut[H] != EMPTY:
                continue
            s2 = cut[:H]
            if sum(1 for v in s2 if v != EMPTY) < 3:
                continue
            r.append(j); c.append(col_states[s2])
        self.Q = mat(r, c, [1.0] * len(r), (len(layers_nf[H]), n0))
        # final column: layers over all column-start states
        layers_f = [dict() for _ in range(H + 1)]
        trans_f = [[] for _ in range(H)]
        done_f = [[] for _ in range(H)]
        for s in col_states:
            t = (EMPTY,) + s
            if t not in layers_f[0]:
                layers_f[0][t] = len(layers_f[0])
        for y in range(H):
            for c, i in list(layers_f[y].items()):
                for c2, occ in cell_moves(c, y, H, True):
                    if c2 == DONE:
                        done_f[y].append((i, occ))
                        continue
                    if c2 not in layers_f[y + 1]:
                        layers_f[y + 1][c2] = len(layers_f[y + 1])
                    trans_f[y].append((i, layers_f[y + 1][c2], occ))
        rows = [i for s, i in col_states.items()]
        cols = [layers_f[0][(EMPTY,) + s] for s in col_states]
        self.F0 = mat(rows, cols, [1.0] * len(rows), (n0, len(layers_f[0])))
        self.cells_f = []
        for y in range(H):
            n_in, n_out = len(layers_f[y]), len(layers_f[y + 1])
            tr = trans_f[y]
            A = mat([i for i, j, o in tr if not o], [j for i, j, o in tr if not o],
                    [1.0 for i, j, o in tr if not o], (n_in, n_out))
            B = mat([i for i, j, o in tr if o], [j for i, j, o in tr if o],
                    [1.0 for i, j, o in tr if o], (n_in, n_out))
            dA = np.zeros(n_in); dB = np.zeros(n_in)
            for i, occ in done_f[y]:
                (dB if occ else dA)[i] += 1.0
            self.cells_f.append((A, B, dA, dB))
        self.nstates = n0
        self.ncuts = sum(len(d) for d in layers_nf)
        self.v0 = np.zeros(n0)
        for s in start:
            self.v0[col_states[s]] = 1.0

    def by_span(self, x, lmax):
        """Float: [S_{H,l}(x) for l = 1..lmax] (sum over start rows)."""
        v = self.v0.copy()
        out = []
        for l in range(1, lmax + 1):
            w = self.F0.T @ v
            done = 0.0
            for A, B, dA, dB in self.cells_f:
                done += w @ dA + x * (w @ dB)
                w = A.T @ w + x * (B.T @ w)
            out.append(done)
            if l < lmax:
                w = self.P0.T @ v
                for A, B in self.cells_nf:
                    w = A.T @ w + x * (B.T @ w)
                v = self.Q.T @ w
        return out


# --------------------------------------------------------------------- weights
def float_ring(x):
    return dict(mul_x=lambda w: w * x, zero=lambda: 0.0, one=lambda: 1.0)


def poly_ring(N):
    def mul_x(w):
        r = np.zeros(N + 1, dtype=object)
        r[1:] = w[:-1]
        return r
    return dict(mul_x=mul_x, zero=lambda: np.zeros(N + 1, dtype=object),
                one=lambda: np.array([1] + [0] * N, dtype=object))


# --------------------------------------------------------------------- brute force
def brute_irreducible_extent(nmax, lmax, H):
    """a[(n,l)] = # irreducible bridges (v0 = (0,0)) with n <= nmax steps, span l <= lmax and
    vertical extent <= H rows."""
    sys.setrecursionlimit(10000)
    a = {}
    visited = {(0, 0), (1, 0)}
    cross = [0] * (lmax + 2)
    cross[0] = 1

    def rec(x, y, n, maxx, ylo, yhi):
        if x == maxx and all(cross[k] >= 3 for k in range(1, x)):
            a[(n, x)] = a.get((n, x), 0) + 1
        if n == nmax:
            return
        for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1)):
            nx, ny = x + dx, y + dy
            if nx < 1 or nx > lmax or (nx, ny) in visited:
                continue
            lo, hi = min(ylo, ny), max(yhi, ny)
            if hi - lo + 1 > H:
                continue
            if dx:
                cross[min(x, nx)] += 1
            visited.add((nx, ny))
            rec(nx, ny, n + 1, max(maxx, nx), lo, hi)
            visited.discard((nx, ny))
            if dx:
                cross[min(x, nx)] -= 1

    rec(1, 0, 1, 1, 0, 0)
    return a


def check(Hmax, N, lmax=6):
    ok = True
    for H in range(1, Hmax + 1):
        ring = poly_ring(N)
        SH = ColumnTM(H, **ring).by_span(lmax)
        SH1 = ColumnTM(H - 1, **ring).by_span(lmax) if H > 1 else [ring['zero']() for _ in range(lmax)]
        br = brute_irreducible_extent(N, lmax, H)
        for l in range(1, lmax + 1):
            tm = [int(v) for v in (SH[l - 1] - SH1[l - 1])]
            bf = [br.get((n, l), 0) for n in range(N + 1)]
            if tm != bf:
                ok = False
                print(f"MISMATCH H={H} l={l}\n tm={tm}\n bf={bf}")
        print(f"H={H}: TM series == DFS for l<={lmax}, n<={N}: {ok}", flush=True)
    return ok


# --------------------------------------------------------------------- tail experiment
def tail(H, x, L, lmax):
    """Float: per-span distinct-bridge weights D_l = S_{H,l} - S_{H-1,l} for l <= lmax and
    the tail sum_{L<l<=lmax} D_l(x)."""
    SH = ColumnTM(H, **float_ring(x)).by_span(lmax)
    SH1 = ColumnTM(H - 1, **float_ring(x)).by_span(lmax)
    D = [SH[i] - SH1[i] for i in range(lmax)]
    return D, sum(D[L:])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--check', nargs=2, type=int, metavar=('HMAX', 'N'))
    ap.add_argument('--tail', nargs=3, type=int, metavar=('L', 'H', 'LMAX'))
    ap.add_argument('--x', type=float)
    a = ap.parse_args()
    if a.check:
        check(*a.check)
    if a.tail:
        L, H, lmax = a.tail
        t0 = time.time()
        D, T = tail(H, a.x, L, lmax)
        print(f"L={L} H={H} x={a.x!r} tail={T:.6e} D_(L+1..)={[f'{d:.3e}' for d in D[L:L+6]]}"
              f" last={D[-1]:.3e} ({time.time()-t0:.1f}s)")


if __name__ == '__main__':
    main()
