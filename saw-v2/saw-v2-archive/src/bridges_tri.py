"""Triangular-lattice SAW bridges by span: brute force, cell transfer matrix, and a rigorous
Kesten lower bound on mu(tri) evaluated at a point (notes/tri-lower-opus.md).

Embedding.  The triangular lattice is Z^2 plus the diagonal (1,1): the neighbours of (x,y) are
(x+-1,y), (x,y+-1), (x+1,y+1), (x-1,y-1).  [In the plane: (a,b) -> a e1 + b e2 with e1 = (1,0),
e2 = (-1/2, sqrt3/2); then (0,1), (1,0), (1,1) are unit vectors at 120, 0 and 60 degrees.]
Bridges are taken with respect to the first coordinate x, i.e. perpendicular to a lattice row
direction: the columns x = const are lattice lines (direction e2).

Conventions (Jensen 2004, same as bridges_tm.py).  A bridge is an n-step SAW w with
x(w_0) < x(w_j) <= x(w_n) for all j >= 1; span l = x(w_n) - x(w_0).  b_{n,l}, a_{n,l} count bridges
and irreducible bridges, B_l(x), A_l(x) their generating functions;
    B_l = A_l + sum_{j=1}^{l-1} B_{l-j} A_j                                    (R)
and sum_{l<=L} A_l(x) >= 1  =>  mu(tri) >= 1/x   (Theorem 1, proof unchanged; notes §1).

Strip picture.  w_1 is (1,0) or (1,1) relative to w_0 (two stubs); w_1..w_n lie in the strip
1 <= x <= l, w_n in column l.  So B_l = 2 * (generating function of self-avoiding paths in the
strip, one end S in the first column, the other end E in the last column, weight x per vertex,
modulo vertical translation).  For l = 1: B_1 = 2x(1+x)/(1-x).

Transfer matrix (notes §2).  Rows bottom to top, vertex by vertex.  Before the vertex (c,y) the
cut is described by its L+1 *frontier vertices* (unprocessed vertices adjacent to processed ones),
in cut order:  U_0..U_c = (0..c, y+1),  D_c..D_{L-1} = (c..L-1, y);  slot j <-> U_j for j <= c,
slot c+1+k <-> D_{c+k}.  Each slot holds the path-edge arriving at that vertex from the processed
side: 0 none, 1 '(' and 2 ')' (ends of a piece whose two ends both cross the cut), 3 S-strand,
4 E-strand, or 5 X = the vertex already has two path edges (two strands met there; it is occupied
and takes no further edge).  Vertex (c,y) sits in slot c+1; its later edges go up -> slot c (U_c),
diagonal -> slot c+1 (U_{c+1}, a new slot, empty), right -> slot c+2 (D_{c+1}).  When an edge
reaches a slot that already holds a strand the two ends are joined at once (loop forbidden,
partner relabelled, S+E = walk complete) and the slot becomes X.  Weight: x per processed occupied
vertex; a completion also pays x for every X vertex still on the frontier.  End of row: shift
(u_0..u_{L-1}, 0) -> (0, u_0..u_{L-1}), exactly as on Z^2.

Usage (pure Python + numpy, small L only; production code is bridges_tri.c):
  python bridges_tri.py --brute 4 10       # b_{n,l}, a_{n,l} by DFS (irreducible by definition)
  python bridges_tri.py --check 5 10       # TM series vs brute force
  python bridges_tri.py --bounds 6         # certified Kesten bounds for L = 1..6
"""

import argparse
import math
import os
import sys
import time
from fractions import Fraction

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bridges_tm import evaluate_stages, floor_dec, irreducible_intervals, _partner  # noqa: E402

EMPTY, OPEN, CLOSE, SS, EE, XX = 0, 1, 2, 3, 4, 5
JENSEN_TRI = Fraction('4.118935')
STEPS = ((1, 0), (-1, 0), (0, 1), (0, -1), (1, 1), (-1, -1))


# ---------------------------------------------------------------- brute force
def brute_bridges(nmax, lmax):
    """b[(n,l)], a[(n,l)] for n <= nmax, 1 <= l <= lmax, by DFS on the triangular lattice.
    Irreducibility is tested from the definition (every split point), not by Lemma 1b."""
    sys.setrecursionlimit(10000)
    b, a = {}, {}
    path = [(0, 0)]
    visited = {(0, 0)}

    def reducible():
        xs = [p[0] for p in path]
        n = len(xs) - 1
        pre = -10 ** 9
        suf = [10 ** 9] * (n + 2)
        for i in range(n, -1, -1):
            suf[i] = min(suf[i + 1], xs[i])
        for j in range(n):
            pre = max(pre, xs[j])
            if 0 < j and pre <= xs[j] < suf[j + 1]:
                return True
        return False

    def rec(n, maxx):
        x, y = path[-1]
        if n >= 1 and x == maxx:
            b[(n, x)] = b.get((n, x), 0) + 1
            if not reducible():
                a[(n, x)] = a.get((n, x), 0) + 1
        if n == nmax:
            return
        for dx, dy in STEPS:
            nx, ny = x + dx, y + dy
            if nx < 1 or nx > lmax or (nx, ny) in visited:
                continue
            visited.add((nx, ny)); path.append((nx, ny))
            rec(n + 1, max(maxx, nx))
            visited.discard((nx, ny)); path.pop()

    rec(0, 0)
    return b, a


# ---------------------------------------------------------------- cell
def _nostrand(t, keep):
    """True if no slot outside `keep` carries a strand (EMPTY and X are allowed)."""
    return all(v in (EMPTY, XX) for j, v in enumerate(t) if j not in keep)


LOOP, DONE = 'loop', 'done'


def _join(t, p, q):
    """Join the strand ends in slots p < q of t, adjacent in strand order (no strand between).
    Returns LOOP (forbidden), DONE (S met E and nothing else is open), or the new state as a list
    with slots p, q cleared and the partner relabelled."""
    u, w = t[p], t[q]
    assert u in (OPEN, CLOSE, SS, EE) and w in (OPEN, CLOSE, SS, EE)
    assert all(t[j] in (EMPTY, XX) for j in range(p + 1, q)), 'join of non-adjacent ends'
    if u == OPEN and w == CLOSE:
        return LOOP                                  # partners: closing them makes a loop
    if {u, w} == {SS, EE}:
        return DONE if _nostrand(t, (p, q)) else LOOP
    assert not (u == w and u in (SS, EE))
    s = list(t)
    s[p] = s[q] = EMPTY
    if u in (SS, EE) or w in (SS, EE):
        fr, i = (u, q) if u in (SS, EE) else (w, p)
        s[_partner(t, i)] = fr                       # the far end of the arc inherits S / E
    elif u == OPEN and w == OPEN:                    # u( w( w) u)  ->  w) becomes '('
        s[_partner(t, q)] = OPEN
    elif u == CLOSE and w == CLOSE:                  # u( w( ... : (u( ... u) w) ...) -> u( becomes ')'
        s[_partner(t, p)] = CLOSE
    # ')' '(' : the two partners become matched to each other, labels unchanged
    return s


def cell(t, c, L):
    """Process the vertex (c, y) (slot c+1).  Returns a list of (new_t, k) with k the exponent of
    x; new_t = None means 'walk completed' (k then includes x for every X still on the cut)."""
    assert L >= 2
    v = t[c + 1]
    last = c == L - 1
    tg = (c,) if last else (c, c + 1, c + 2)        # up, diagonal, right
    hasS, hasE = SS in t, EE in t
    base = list(t)
    base[c + 1] = EMPTY                              # slot c+1 is now the new vertex U_{c+1}
    nX = base.count(XX)
    out = []

    def finish(s, k):
        out.append((tuple(s), k))

    def join_at(tt, i, j, xslots):
        """join ends at slots i, j of tt; mark xslots as X; emit."""
        r = _join(tt, min(i, j), max(i, j))
        if r is LOOP:
            return
        if r is DONE:
            out.append((None, 1 + nX + len(xslots)))
            return
        for z in xslots:
            r[z] = XX
        finish(r, 1)

    if v == XX:                                      # saturated: occupied, no further edge
        finish(base, 1)
        return out

    if v == EMPTY:
        finish(base, 0)                              # empty vertex
        # new piece with two later edges (i < j), both ends on the cut
        for ii in range(len(tg)):
            for jj in range(ii + 1, len(tg)):
                i, j = tg[ii], tg[jj]
                bi, bj = base[i], base[j]
                if bi == XX or bj == XX:
                    continue
                s = list(base)
                if bi == EMPTY and bj == EMPTY:
                    s[i], s[j] = OPEN, CLOSE
                    finish(s, 1)
                elif bj == EMPTY:                    # extends the strand at i, which moves to j
                    s[j], s[i] = bi, XX
                    finish(s, 1)
                elif bi == EMPTY:
                    s[i], s[j] = bj, XX
                    finish(s, 1)
                else:                                # joins the strands at i and j
                    join_at(base, i, j, (i, j))
        # new endpoint (degree 1): S in the first column, E in the last column
        for lab, ok in ((SS, c == 0 and not hasS), (EE, last and not hasE)):
            if not ok:
                continue
            for i in tg:
                bi = base[i]
                if bi == XX:
                    continue
                if bi == EMPTY:
                    s = list(base)
                    s[i] = lab
                    finish(s, 1)
                else:
                    t2 = list(base)
                    t2[c + 1] = lab                  # the endpoint strand, located at this vertex
                    join_at(t2, c + 1, i, (i,))
        return out

    # exactly one incoming strand v: continue it ...
    for i in tg:
        if i == c + 1:
            finish(t, 1)                             # diagonal: the label stays in slot c+1
            continue
        bi = t[i]
        if bi == XX:
            continue
        if bi == EMPTY:
            s = list(base)
            s[i] = v
            finish(s, 1)
        else:
            join_at(t, c + 1, i, (i,))
    # ... or end it here (this vertex is an endpoint of the walk)
    if v in (OPEN, CLOSE):
        p = _partner(t, c + 1)
        for lab, ok in ((SS, c == 0 and not hasS), (EE, last and not hasE)):
            if ok:
                s = list(base)
                s[p] = lab
                finish(s, 1)
    elif (v == SS and last and not hasE) or (v == EE and c == 0 and not hasS):
        if _nostrand(t, (c + 1,)):
            out.append((None, 1 + nX))
    return out


def valid_state(t):
    """Planar invariants (notes Lemma 3'): '(' ')' well nested, S/E at depth 0, at most one each,
    S left of E.  X slots are ignored."""
    d, seen = 0, []
    for v in t:
        if v == OPEN:
            d += 1
        elif v == CLOSE:
            d -= 1
            if d < 0:
                return False
        elif v in (SS, EE):
            if d != 0:
                return False
            seen.append(v)
    return d == 0 and seen in ([], [SS], [EE], [SS, EE])


class CellTM:
    """Cell-factored strip transfer matrix for span-L triangular bridges (L >= 2).
    V_c = cut states before the vertex in column c (BFS from the empty cut).  Completions go to a
    virtual target nout with multiplicity 2 (the two stubs) and exponent k."""

    def __init__(self, L):
        assert L >= 2
        self.L = L
        zero = (EMPTY,) * (L + 1)
        idx = [dict() for _ in range(L)]
        lists = [[] for _ in range(L)]
        idx[0][zero] = 0
        lists[0].append(zero)
        edges = [([], [], [], []) for _ in range(L)]      # src, dst, k, mult
        done_pos = [0] * L
        changed = True
        while changed:
            changed = False
            for c in range(L):
                lst = lists[c]
                while done_pos[c] < len(lst):
                    i = done_pos[c]
                    t = lst[i]
                    done_pos[c] += 1
                    changed = True
                    for t2, k in cell(t, c, L):
                        e = edges[c]
                        if t2 is None:
                            e[0].append(i); e[1].append(-1); e[2].append(k); e[3].append(2)
                            continue
                        if c == L - 1:
                            assert t2[L] == EMPTY
                            t2, cn = (EMPTY,) + t2[:L], 0
                        else:
                            cn = c + 1
                        j = idx[cn].get(t2)
                        if j is None:
                            j = idx[cn][t2] = len(lists[cn])
                            lists[cn].append(t2)
                        e[0].append(i); e[1].append(j); e[2].append(k); e[3].append(1)
        self.sizes = [len(l) for l in lists]
        self.lists = lists
        # the empty row on the empty state is not a configuration: drop the edge 0 -> 0 of the
        # last stage (equivalently, zero the empty state after each row, as the C code does)
        self._stages = []
        for c in range(L):
            nout = self.sizes[(c + 1) % L]
            src, dst, k, mult = (np.array(v, dtype=np.int64) for v in edges[c])
            dst = np.where(dst < 0, nout, dst)
            self._stages.append(dict(src=src, dst=dst, deg=k, mult=mult.astype(np.float64), nout=nout,
                                     maxin=int(np.bincount(dst, minlength=nout + 1).max())))
        self.nstates = self.sizes[0]
        self.nmid = max(self.sizes)
        self.nnz = sum(len(st['src']) for st in self._stages)
        self.kmax = max(int(st['deg'].max()) for st in self._stages)

    def stages(self):
        return self._stages

    def evaluate(self, x, **kw):
        # evaluate_stages (bridges_tm.py) zeroes the empty state after every row; its 'L' argument
        # is only the largest power of x needed
        return evaluate_stages(self._stages, max(self.L, self.kmax), x, **kw)

    def series(self, N):
        """[b_{n,L} for n = 0..N] exactly (python ints), stub factor 2 included."""
        L = self.L
        f = {0: [1] + [0] * N}
        b = [0] * (N + 1)
        for R in range(N + 1):
            for c, st in enumerate(self._stages):
                g = {}
                nout = st['nout']
                for s, d, k, m in zip(st['src'].tolist(), st['dst'].tolist(), st['deg'].tolist(),
                                      st['mult'].tolist()):
                    if s not in f:
                        continue
                    poly = f[s]
                    tgt = b if d == nout else g.setdefault(d, [0] * (N + 1))
                    m = int(m)
                    for n in range(N + 1 - k):
                        if poly[n]:
                            tgt[n + k] += m * poly[n]
                f = g
            f.pop(0, None)                       # lowest row occupied
            f = {s: p for s, p in f.items() if any(p)}
            if not f:
                break
        return b


def B1(x, rigorous=True):
    """Span-1 bridges: B_1 = 2x(1+x)/(1-x) exactly."""
    if rigorous:
        X = Fraction(x)
        v = 2 * X * (1 + X) / (1 - X)
        return v, v, {'rows': 0, 'theta': 0.0}
    return 2 * x * (1 + x) / (1 - x), 2 * (1 + 2 * x - x * x) / (1 - x) ** 2, {}


def kesten_sum_float(tms, x):
    B, dB = [None], [None]
    for l in range(1, len(tms)):
        if l == 1:
            v, dv, _ = B1(x, rigorous=False)
        else:
            v, dv, _ = tms[l].evaluate(x, rigorous=False, rtol=1e-14, deriv=True)
        B.append(v); dB.append(dv)
    A, dA = [None], [None]
    for l in range(1, len(B)):
        A.append(B[l] - sum(A[l - k] * B[k] for k in range(1, l)))
        dA.append(dB[l] - sum(dA[l - k] * B[k] + A[l - k] * dB[k] for k in range(1, l)))
    return sum(A[1:]), sum(dA[1:]), A


def kesten_root(tms, x0, maxit=60):
    x = x0
    for _ in range(maxit):
        F, dF, _ = kesten_sum_float(tms, x)
        if not math.isfinite(F):
            x *= 0.999
            continue
        step = (F - 1) / dF
        x -= step
        if abs(step) < 1e-15 * x:
            break
    return x


def certify(tms, x, rtol=1e-14):
    """Rigorous: (sum A_l^lo, Blo, Bhi, Alo, Ahi, info).  If sum >= 1 then mu(tri) >= 1/x."""
    Blo, Bhi, info = [None], [None], [None]
    for l in range(1, len(tms)):
        lo, hi, inf = B1(x) if l == 1 else tms[l].evaluate(x, rigorous=True, rtol=rtol)
        Blo.append(lo); Bhi.append(hi); info.append(inf)
    Alo, Ahi = irreducible_intervals(Blo, Bhi)
    return sum(Alo[1:]), Blo, Bhi, Alo, Ahi, info


def bounds(Lmax, verbose=True, tlimit=None):
    t00 = time.time()
    tms = [None, None]
    x = (math.sqrt(17) - 3) / 4 + 1e-3
    rows = []
    for L in range(1, Lmax + 1):
        t0 = time.time()
        if L >= 2:
            tms.append(CellTM(L))
        tbuild = time.time() - t0
        xr = kesten_root(tms, x)
        xc = xr
        for _ in range(40):
            xc = xc * (1 + 4e-13)
            s, Blo, Bhi, Alo, Ahi, info = certify(tms, xc)
            if s >= 1:
                break
        assert s >= 1
        bound = floor_dec(1 / Fraction(xc))
        tm = tms[L]
        st = tm.nstates if L >= 2 else 1
        inf = info[L]
        rec = dict(L=L, bound=bound, xc=xc, states=st, nmid=tm.nmid if L >= 2 else 1,
                   nnz=tm.nnz if L >= 2 else 0, rows=inf['rows'], theta=inf['theta'],
                   AL=float(Alo[L]), BL=float(Blo[L]), sec=time.time() - t0)
        rows.append(rec)
        if verbose:
            print(f"L={L:2d}  mu(tri) >= {float(bound):.9f}  x_c={xc.hex()}  states={st:6d}/{rec['nmid']:6d}"
                  f" nnz={rec['nnz']:7d} rows={inf['rows']:4d} theta_row={inf['theta']:.4f}"
                  f"  A_L={float(Alo[L]):.3e} B_L={float(Blo[L]):.3e}  sumAlo-1={float(s - 1):.2e}"
                  f"  build {tbuild:.1f}s total {time.time() - t0:.1f}s", flush=True)
        x = xr
        if tlimit and time.time() - t00 > tlimit:
            break
    return rows, tms


def check(lmax, nmax):
    t0 = time.time()
    b, a = brute_bridges(nmax, lmax)
    tb = time.time() - t0
    ok = True
    Bser = [None, [0, 2] + [4] * (nmax - 1)]
    for l in range(2, lmax + 1):
        Bser.append(CellTM(l).series(nmax))
    Aser = [None]
    for l in range(1, lmax + 1):
        got = Bser[l][1:]
        want = [b.get((n, l), 0) for n in range(1, nmax + 1)]
        s = list(Bser[l])
        for k in range(1, l):
            for n in range(nmax + 1):
                s[n] -= sum(Aser[l - k][i] * Bser[k][n - i] for i in range(n + 1))
        Aser.append(s)
        wa = [a.get((n, l), 0) for n in range(1, nmax + 1)]
        print(f"l={l} b TM==brute: {got == want}; a (R)==brute(definition): {s[1:] == wa}  b={got}")
        print(f"      a={s[1:]}")
        ok &= got == want and s[1:] == wa
    print('ALL OK' if ok else 'MISMATCH', f'(brute {tb:.1f}s, total {time.time() - t0:.1f}s)')
    return ok


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--brute', nargs=2, type=int, metavar=('LMAX', 'NMAX'))
    ap.add_argument('--check', nargs=2, type=int, metavar=('LMAX', 'NMAX'))
    ap.add_argument('--bounds', type=int, metavar='LMAX')
    ap.add_argument('--tlimit', type=float, default=None)
    ap.add_argument('--states', type=int, metavar='LMAX', help='state counts and Lemma 3 check')
    args = ap.parse_args()
    if args.brute:
        lmax, nmax = args.brute
        b, a = brute_bridges(nmax, lmax)
        for l in range(1, lmax + 1):
            print(f"l={l} b:", [b.get((n, l), 0) for n in range(1, nmax + 1)])
            print(f"l={l} a:", [a.get((n, l), 0) for n in range(1, nmax + 1)])
    if args.check:
        check(*args.check)
    if args.states:
        for L in range(2, args.states + 1):
            t0 = time.time()
            tm = CellTM(L)
            bad = sum(not valid_state(t) for lst in tm.lists for t in lst)
            print(f"L={L}: S={tm.nstates} mid={tm.nmid} nnz={tm.nnz} kmax={tm.kmax} invalid={bad}"
                  f" ({time.time() - t0:.1f}s)", flush=True)
    if args.bounds:
        bounds(args.bounds, tlimit=args.tlimit)


if __name__ == '__main__':
    main()
