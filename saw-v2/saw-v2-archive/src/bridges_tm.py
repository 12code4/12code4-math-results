"""Square-lattice SAW bridges by span: brute force, strip transfer matrix, and a
rigorous Kesten lower bound on mu evaluated at a point (target T3 / spec S3).

Conventions (Jensen 2004).  A bridge is an n-step SAW w with x(w_0) < x(w_j) <= x(w_n)
for all j >= 1; its span is l = x(w_n) - x(w_0).  b_{n,l}, a_{n,l} count bridges and
irreducible bridges; B_l(x), A_l(x) are their generating functions.  Then
    B_l = A_l + sum_{k=1}^{l-1} A_{l-k} B_k                                  (R)
and if sum_{l<=L} A_l(x*) >= 1 then mu >= 1/x*  (Kesten; proof in notes/lower-bound-opus.md).

Strip picture.  A span-l bridge is the stub (0,0)->(1,0) followed by a SAW in the strip
of columns 1..l that starts at (1,0) and ends in column l.  Its weight x^n is x per
*vertex in the strip*.  Modulo vertical translation it is a self-avoiding path in the
strip with one end ("S") in the first column and the other ("E") in the last column.

Transfer matrix.  Rows are added bottom to top, one vertex at a time (kinked cut).
The cut has L+1 slots: up-edges of already-processed vertices, the horizontal kink edge,
down-edges of the rest.  Slot labels: 0 empty, 1 '(' and 2 ')' (the two cut-ends of a
piece whose both ends are above the cut), 3 S-strand, 4 E-strand.  Planarity makes '(' ')'
a well-nested word, and S/E strands sit at nesting depth 0 with S left of E (notes, Lemma 3).
The first row is the lowest row of the walk (translation fixed), completion = the S- and
E-strands meet.  Row-to-row matrix T(x) has entries sum_k m_k x^k (k = vertices in the row).

Rigorous point evaluation (no length truncation): forward iteration f_{R+1} = f_R T with
outward-rounded float intervals; P_R = completed weight.  Tail: if f_{R+1} <= theta f_R
componentwise with theta < 1, then all later completions are <= c_{R+1} theta/(1-theta)
(notes, Lemma 4).  Float rounding is bounded a priori (nonnegative data, gamma_k bound).

Usage:
  python bridges_tm.py --brute 4 16        # b_{n,l}, a_{n,l} by DFS (l<=4, n<=16)
  python bridges_tm.py --check 5 18        # TM series vs brute force
  python bridges_tm.py --bounds 8          # rigorous Kesten bounds for L = 1..8
  python bridges_tm.py --ntrunc 6 150      # Jensen's N-truncated bound vs point evaluation
Pure Python + numpy, for small L only.  Production code: spec S3 in the notes.
"""

import argparse
import math
import sys
import time
from fractions import Fraction

import numpy as np

EMPTY, OPEN, CLOSE, SS, EE = 0, 1, 2, 3, 4
U = 2.0 ** -53  # unit roundoff of IEEE double


# ---------------------------------------------------------------- brute force
def brute_bridges(nmax, lmax):
    """b[(n,l)], a[(n,l)] for n <= nmax, 1 <= l <= lmax, by DFS (Jensen's convention)."""
    sys.setrecursionlimit(10000)
    b, a = {}, {}
    visited = {(0, 0), (1, 0)}
    cross = [0] * (lmax + 2)  # cross[k] = # horizontal edges between columns k, k+1
    cross[0] = 1

    def rec(x, y, n, maxx):
        if x == maxx:
            b[(n, x)] = b.get((n, x), 0) + 1
            if all(cross[k] >= 2 for k in range(1, x)):
                a[(n, x)] = a.get((n, x), 0) + 1
        if n == nmax:
            return
        for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1)):
            nx, ny = x + dx, y + dy
            if nx < 1 or nx > lmax or (nx, ny) in visited:
                continue
            if dx:
                cross[min(x, nx)] += 1
            visited.add((nx, ny))
            rec(nx, ny, n + 1, max(maxx, nx))
            visited.discard((nx, ny))
            if dx:
                cross[min(x, nx)] -= 1

    rec(1, 0, 1, 1)
    return b, a


# ---------------------------------------------------------------- transfer matrix
def _partner(t, i):
    if t[i] == OPEN:
        d = 0
        for j in range(i, len(t)):
            if t[j] == OPEN:
                d += 1
            elif t[j] == CLOSE:
                d -= 1
                if d == 0:
                    return j
    else:
        d = 0
        for j in range(i, -1, -1):
            if t[j] == CLOSE:
                d += 1
            elif t[j] == OPEN:
                d -= 1
                if d == 0:
                    return j
    raise ValueError('unmatched')


def _only(t, keep):
    """True if every slot outside `keep` is empty."""
    return all(v == EMPTY for j, v in enumerate(t) if j not in keep)


def cell(t, c, L):
    """Process the vertex in column c (0-based) of the current row.
    Returns a list of (new_t or None, occupied 0/1); None means 'walk completed'."""
    a, b = t[c], t[c + 1]           # from the left (kink edge) and from below
    last = (c == L - 1)
    out = []

    def put(up, right, occ=1, extra=None):
        s = list(t)
        s[c], s[c + 1] = up, right
        if extra:
            for j, v in extra:
                s[j] = v
        out.append((tuple(s), occ))

    hasS, hasE = SS in t, EE in t
    if a == EMPTY and b == EMPTY:
        put(EMPTY, EMPTY, 0)
        if not last:
            put(OPEN, CLOSE)                     # new piece, both ends above the cut
        if c == 0 and not hasS:                  # start vertex S (degree 1)
            put(SS, EMPTY)
            put(EMPTY, SS)                       # L >= 2 here, so a right edge exists
        if last and not hasE:                    # end vertex E (degree 1), up only
            put(EE, EMPTY)
        return out

    if a == EMPTY or b == EMPTY:                 # exactly one incoming strand
        v, i = (a, c) if a != EMPTY else (b, c + 1)
        put(v, EMPTY)
        if not last:
            put(EMPTY, v)
        # terminate here: this vertex is an endpoint
        if v in (OPEN, CLOSE):
            p = _partner(t, i)
            if c == 0 and not hasS:
                put(EMPTY, EMPTY, 1, [(p, SS)])
            if last and not hasE:
                put(EMPTY, EMPTY, 1, [(p, EE)])
        elif v == SS and last and not hasE:
            if _only(t, (i,)):
                out.append((None, 1))
        elif v == EE and c == 0 and not hasS:
            if _only(t, (i,)):
                out.append((None, 1))
        return out

    # two incoming strands: join them, no outgoing edge
    if a == OPEN and b == CLOSE:
        return out                               # would close a loop
    if {a, b} == {SS, EE}:
        if _only(t, (c, c + 1)):
            out.append((None, 1))
        return out
    if a in (SS, EE) or b in (SS, EE):
        free, (arc, i) = (a, (b, c + 1)) if a in (SS, EE) else (b, (a, c))
        p = _partner(t, i)
        put(EMPTY, EMPTY, 1, [(p, free)])
        return out
    pa, pb = _partner(t, c), _partner(t, c + 1)
    if a == OPEN and b == OPEN:                  # nested: pb < pa, joined piece (pb, pa)
        put(EMPTY, EMPTY, 1, [(pb, OPEN)])
    elif a == CLOSE and b == CLOSE:              # nested: pb < pa
        put(EMPTY, EMPTY, 1, [(pa, CLOSE)])
    else:                                        # ')' '(' : piece (pa, pb), labels unchanged
        put(EMPTY, EMPTY, 1)
    return out


def row(t, L, memo):
    """All ways to fill one row from row-boundary state t.
    Returns ({next_state: {k: mult}}, {k: mult of completions}), k = occupied vertices."""
    cur = {t: {0: 1}}
    done = {}
    for c in range(L):
        nxt = {}
        for s, poly in cur.items():
            key = (s, c)
            if key not in memo:
                memo[key] = cell(s, c, L)
            for s2, occ in memo[key]:
                tgt = done if s2 is None else nxt.setdefault(s2, {})
                for k, m in poly.items():
                    tgt[k + occ] = tgt.get(k + occ, 0) + m
        cur = nxt
    res = {}
    for s, poly in cur.items():
        assert s[L] == EMPTY
        res[(EMPTY,) + s[:L]] = poly
    return res, done


def valid_state(t):
    """Lemma 3 invariant: '(' ')' well nested, S/E at depth 0, at most one each, S left of E."""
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


class StripTM:
    """Row transfer matrix for span-L bridges (L >= 2)."""

    def __init__(self, L):
        assert L >= 2
        self.L = L
        zero = (EMPTY,) * (L + 1)
        memo = {}
        index = {zero: 0}
        states = [zero]
        src, dst, deg, mult = [], [], [], []
        dsrc, ddeg, dmult = [], [], []
        i = 0
        while i < len(states):
            s = states[i]
            nxt, done = row(s, L, memo)
            for s2, poly in nxt.items():
                if s2 not in index:
                    index[s2] = len(states)
                    states.append(s2)
                for k, m in poly.items():
                    src.append(i); dst.append(index[s2]); deg.append(k); mult.append(m)
            for k, m in done.items():
                dsrc.append(i); ddeg.append(k); dmult.append(m)
            i += 1
        self.states, self.index, self.zero = states, index, 0
        S = len(states)
        self.nstates = S
        # completions go to a virtual node S
        self.src = np.array(src + dsrc, dtype=np.int64)
        self.dst = np.array(dst + [S] * len(dsrc), dtype=np.int64)
        self.deg = np.array(deg + ddeg, dtype=np.int64)
        self.mult = np.array(mult + dmult, dtype=np.float64)
        assert self.mult.max() < 2 ** 52
        # the empty row on the empty state is not a configuration (lowest row is occupied)
        keep = ~((self.src == 0) & (self.dst == 0))
        self.src, self.dst, self.deg, self.mult = (self.src[keep], self.dst[keep],
                                                    self.deg[keep], self.mult[keep])
        assert not np.any((self.dst == 0)), 'empty state re-entered'
        self.maxin = int(np.bincount(self.dst, minlength=S + 1).max())
        self.nnz = len(self.src)

    # ---- exact series (python ints) by direct iteration
    def series(self, N):
        """[b_{n,L} for n = 0..N] exactly."""
        S = self.nstates
        L = self.L
        f = {0: [1] + [0] * N}
        b = [0] * (N + 1)
        by_src = {}
        for e in range(self.nnz):
            by_src.setdefault(int(self.src[e]), []).append(
                (int(self.dst[e]), int(self.deg[e]), int(self.mult[e])))
        for _ in range(N):
            g = {}
            for s, poly in f.items():
                for d, k, m in by_src.get(s, ()):
                    if d == S:
                        tgt = b
                    else:
                        tgt = g.setdefault(d, [0] * (N + 1))
                    for n in range(N + 1 - k):
                        if poly[n]:
                            tgt[n + k] += m * poly[n]
            f = {s: p for s, p in g.items() if any(p)}
            if not f:
                break
        return b

    # ---- float series (approximate) for truncation studies
    def series_float(self, N):
        S = self.nstates
        order = np.argsort(self.dst, kind='stable')
        src, dst, deg, mult = (self.src[order], self.dst[order], self.deg[order],
                               self.mult[order])
        f = np.zeros((S + 1, N + 1))
        f[0, 0] = 1.0
        b = np.zeros(N + 1)
        for _ in range(N):
            g = np.zeros((S + 1, N + 1))
            for k in np.unique(deg):
                sel = deg == k
                contrib = mult[sel, None] * f[src[sel], :N + 1 - k]
                ds = dst[sel]                    # sorted, so reduceat sums per target
                starts = np.flatnonzero(np.r_[True, ds[1:] != ds[:-1]])
                sums = np.add.reduceat(contrib, starts, axis=0)
                g[ds[starts], k:] += sums
            b += g[S]
            g[S] = 0
            f = g
            if not f.any():
                break
        return b

    # ---- point evaluation
    def stages(self):
        return [dict(src=self.src, dst=self.dst, deg=self.deg, mult=self.mult,
                     nout=self.nstates, maxin=self.maxin)]

    def evaluate(self, x, **kw):
        return evaluate_stages(self.stages(), self.L, x, **kw)


class CellTM:
    """Same transfer matrix, factored into L single-vertex steps (the production layout).
    V_c = cut states before the vertex in column c; stage c maps V_c -> V_{c+1}, and the
    last stage maps straight into V_0 of the next row (shift of the kink)."""

    def __init__(self, L):
        assert L >= 2
        self.L = L
        zero = (EMPTY,) * (L + 1)
        idx = [dict() for _ in range(L)]
        lists = [[] for _ in range(L)]
        idx[0][zero] = 0
        lists[0].append(zero)
        edges = [([], [], [], [], []) for _ in range(L)]   # src, dst, occ, mult, right
        # BFS over (c, state); V_0 can grow while processing the last stage, so loop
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
                    for t2, occ in cell(t, c, L):
                        e = edges[c]
                        if t2 is None:
                            e[0].append(i); e[1].append(-1); e[2].append(occ); e[3].append(1)
                            e[4].append(0)
                            continue
                        right = int(c < L - 1 and t2[c + 1] != EMPTY)
                        if c == L - 1:
                            assert t2[L] == EMPTY
                            t2, cn = (EMPTY,) + t2[:L], 0
                        else:
                            cn = c + 1
                        j = idx[cn].get(t2)
                        if j is None:
                            j = idx[cn][t2] = len(lists[cn])
                            lists[cn].append(t2)
                        e[0].append(i); e[1].append(j); e[2].append(occ); e[3].append(1)
                        e[4].append(right)
        self.sizes = [len(l) for l in lists]
        self.lists = lists
        self._stages = []
        for c in range(L):
            nout = self.sizes[(c + 1) % L]
            src, dst, occ, mult, right = (np.array(v, dtype=np.int64) for v in edges[c])
            dst = np.where(dst < 0, nout, dst)
            self._stages.append(dict(src=src, dst=dst, deg=occ, mult=mult.astype(np.float64),
                                     right=right,
                                     nout=nout,
                                     maxin=int(np.bincount(dst, minlength=nout + 1).max())))
        self.nstates = self.sizes[0]
        self.nmid = max(self.sizes)
        self.nnz = sum(len(st['src']) for st in self._stages)

    def stages(self):
        return self._stages

    def evaluate(self, x, **kw):
        return evaluate_stages(self._stages, self.L, x, **kw)

    def evaluate_marked(self, x, k, y):
        """Float value of sum over span-L bridges of x^n y^{c_k}, c_k = # edges between
        columns k and k+1 (1-based, 1 <= k <= L-1)."""
        st2 = []
        for c, st in enumerate(self._stages):
            d = dict(st)
            if c == k - 1:
                d['mult'] = st['mult'] * np.where(st['right'] == 1, y, 1.0)
            st2.append(d)
        return evaluate_stages(st2, self.L, x, rigorous=False, rtol=1e-13)[0]


def _xpow_interval(x, kmax):
    X = Fraction(x)
    lo, hi = [], []
    for k in range(kmax + 1):
        v = X ** k
        f = float(v)
        lo.append(f if Fraction(f) <= v else math.nextafter(f, 0.0))
        hi.append(f if Fraction(f) >= v else math.nextafter(f, math.inf))
    return np.array(lo), np.array(hi)


def evaluate_stages(stages, L, x, rigorous=True, rtol=1e-15, maxrows=100000, deriv=False):
    """B_L(x) by forward iteration over rows; each row = the given stages in order.
    rigorous=True:  returns (lo, hi, info), Fractions with lo <= B_L(x) <= hi (Lemma 4).
    rigorous=False: returns (value, d value/dx, info) in plain floats."""
    n0 = stages[0]['src'].max() + 1 if len(stages[0]['src']) else 1
    n0 = max(n0, stages[-1]['nout'])
    if not rigorous:
        ws = [st['mult'] * x ** st['deg'] for st in stages]
        dws = [st['mult'] * st['deg'] * x ** np.maximum(st['deg'] - 1, 0) for st in stages]
        f = np.zeros(n0); f[0] = 1.0
        df = np.zeros(n0)
        P = dP = 0.0
        for R in range(maxrows):
            fprev = f
            c = 0.0
            for st, w, dw in zip(stages, ws, dws):
                n = st['nout']
                g = np.bincount(st['dst'], w * f[st['src']], minlength=n + 1)
                if deriv:
                    dg = np.bincount(st['dst'], w * df[st['src']] + dw * f[st['src']],
                                     minlength=n + 1)
                    dP += dg[n]; df = dg[:n]
                c += g[n]; f = g[:n]
            P += c
            f = f.copy(); f[0] = 0.0
            if deriv:
                df = df.copy(); df[0] = 0.0
            if R > 2:
                m = fprev > 0
                theta = np.max(f[m] / fprev[m]) if m.any() else 0.0
                if theta < 1 and c * theta / (1 - theta) < rtol * P * (1e-2 if deriv else 1):
                    return P, dP, {'rows': R + 1, 'theta': theta}
                if R > 5000:
                    return math.inf, math.inf, {'rows': R + 1, 'theta': theta}
        return P, dP, {'rows': maxrows, 'theta': None}
    # ---- rigorous: outward-rounded intervals, nonnegative data (gamma_k error bound)
    xlo, xhi = _xpow_interval(x, L)
    ws = [(st['mult'] * xlo[st['deg']], st['mult'] * xhi[st['deg']]) for st in stages]
    flo = np.zeros(n0); flo[0] = 1.0
    fhi = flo.copy()
    Plo, Phi = Fraction(0), Fraction(0)
    for R in range(maxrows):
        plo, phi = flo, fhi
        clo = chi = Fraction(0)
        for st, (wlo, whi) in zip(stages, ws):
            n = st['nout']
            delta = 2.0 * (st['maxin'] + 5) * U
            raw = np.bincount(st['dst'], wlo * flo[st['src']], minlength=n + 1)
            glo = np.nextafter(np.nextafter(raw * (1.0 - delta), 0.0), 0.0)
            raw = np.bincount(st['dst'], whi * fhi[st['src']], minlength=n + 1)
            # an exact zero (all terms zero) stays zero; nonzero sums are pushed up
            ghi = np.where(raw > 0, np.nextafter(np.nextafter(raw * (1.0 + delta), np.inf),
                                                 np.inf), 0.0)
            clo += Fraction(float(glo[n])); chi += Fraction(float(ghi[n]))
            flo, fhi = glo[:n], ghi[:n]
        flo = flo.copy(); fhi = fhi.copy()
        flo[0] = fhi[0] = 0.0
        Plo += clo; Phi += chi
        nz = fhi > 0
        assert np.all(fhi[nz] > 1e-280), 'underflow: stop earlier'
        if R >= 1 and np.all(plo[nz] > 0):
            ratio = fhi[nz] / plo[nz]
            theta = float(np.nextafter(np.nextafter(ratio.max(), np.inf), np.inf))
            if theta < 1:
                th = Fraction(theta)
                tail = chi * th / (1 - th)
                if tail < Fraction(rtol) * Plo:
                    return Plo, Phi + tail, {'rows': R + 1, 'theta': theta}
    raise RuntimeError('no certificate within maxrows')


def B1(x, rigorous=True):
    """Span-1 bridges: B_1 = x(1+x)/(1-x) exactly."""
    if rigorous:
        X = Fraction(x)
        v = X * (1 + X) / (1 - X)
        return v, v, {'rows': 0, 'theta': 0.0}
    return x * (1 + x) / (1 - x), (1 + 2 * x - x * x) / (1 - x) ** 2, {}


# ---------------------------------------------------------------- Kesten bound
def irreducible_from_bridges(Bs):
    """Recursion (R): A_l = B_l - sum_{k=1}^{l-1} A_{l-k} B_k  (lists indexed from 1)."""
    A = [None]
    for l in range(1, len(Bs)):
        A.append(Bs[l] - sum(A[l - k] * Bs[k] for k in range(1, l)))
    return A


def irreducible_intervals(Blo, Bhi):
    """Interval version of (R); A_l >= 0 is used to clip lower ends."""
    Alo, Ahi = [None], [None]
    for l in range(1, len(Blo)):
        lo = Blo[l] - sum(Ahi[l - k] * Bhi[k] for k in range(1, l))
        hi = Bhi[l] - sum(max(Alo[l - k], 0) * Blo[k] for k in range(1, l))
        Alo.append(lo)
        Ahi.append(hi)
    return Alo, Ahi


def kesten_sum_float(tms, x):
    """(sum_{l<=L} A_l(x), d/dx) in floats; tms[l] = StripTM(l) for l >= 2."""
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
    """Newton for sum A_l(x) = 1 starting at x0 (from the right)."""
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
    """Rigorous: returns (sumAlo, info list).  If sumAlo >= 1 then mu >= 1/x."""
    Blo, Bhi, info = [None], [None], [None]
    for l in range(1, len(tms)):
        lo, hi, inf = B1(x) if l == 1 else tms[l].evaluate(x, rigorous=True, rtol=rtol)
        Blo.append(lo); Bhi.append(hi); info.append(inf)
    Alo, Ahi = irreducible_intervals(Blo, Bhi)
    return sum(Alo[1:]), Blo, Bhi, Alo, Ahi, info


# ---------------------------------------------------------------- column insertion (idea, notes S4)
def marked_irreducible(tms, x, y, L):
    """Floats: A_l(x) and A_l^{(k)}(x,y) = sum over irreducible span-l bridges of
    x^n y^{c_k}, for l <= L, 1 <= k < l, via the marked renewal recursion (notes, eq. (M)):
      B_l^{(k)} = A_l^{(k)} + sum_{j=1}^{l-1} [ B_{l-j} A_j^{(k-l+j)}  if k > l-j
                                              y B_{l-j} A_j          if k = l-j
                                              B_{l-j}^{(k)} A_j      if k < l-j ]."""
    B = [None, B1(x, rigorous=False)[0]]
    for l in range(2, L + 1):
        B.append(tms[l].evaluate(x, rigorous=False, rtol=1e-13)[0])
    A = irreducible_from_bridges(B)
    Bm = [None, {}]
    Am = [None, {}]
    for l in range(2, L + 1):
        Bm.append({k: tms[l].evaluate_marked(x, k, y) for k in range(1, l)})
        Am.append({})
        for k in range(1, l):
            v = Bm[l][k]
            for j in range(1, l):
                p = l - j          # prefix span, gap p is the junction
                if k > p:
                    v -= B[p] * Am[j][k - p]
                elif k == p:
                    v -= y * B[p] * A[j]
                else:
                    v -= Bm[p][k] * A[j]
            Am[l][k] = v
    return A, Am


def insertion_root(tms, L, x0, J=2):
    """Root of sum_{l<=L} A_l(x) + max_k sum_{j=1}^{J} A_L^{(k)}(x, x^j) = 1 (secant, floats)."""
    def F(x):
        tot = None
        for j in range(1, J + 1):
            A, Am = marked_irreducible(tms, x, x ** j, L)
            if tot is None:
                tot = {k: 0.0 for k in Am[L]}
                base = sum(A[1:])
            for k in Am[L]:
                tot[k] += Am[L][k]
        kbest = max(tot, key=tot.get)
        return base + tot[kbest] - 1, kbest, tot[kbest]
    xa, xb = x0, x0 * (1 - 1e-4)
    fa, fb = F(xa)[0], F(xb)[0]
    for _ in range(30):
        xc = xb - fb * (xb - xa) / (fb - fa)
        xa, fa = xb, fb
        xb = xc
        fb, kb, g = F(xb)
        if abs(xb - xa) < 1e-14:
            break
    return xb, kb, g


def floor_dec(q, d=9):
    return math.floor(q * 10 ** d) / Fraction(10 ** d)


def bounds(Lmax, verbose=True, cls=None):
    cls = cls or CellTM
    tms = [None, None]
    x = math.sqrt(2) - 1 + 1e-3
    rows = []
    for L in range(1, Lmax + 1):
        t0 = time.time()
        if L >= 2:
            tms.append(cls(L))
        tbuild = time.time() - t0
        xr = kesten_root(tms, x)
        # certify at a double slightly above the float root
        xc = xr
        for _ in range(40):
            xc = xc * (1 + 4e-13)
            s, Blo, Bhi, Alo, Ahi, info = certify(tms, xc)
            if s >= 1:
                break
        assert s >= 1
        bound = floor_dec(1 / Fraction(xc))
        st = tms[L].nstates if L >= 2 else 1
        nnz = tms[L].nnz if L >= 2 else 0
        nmid = getattr(tms[L], 'nmid', st) if L >= 2 else 1
        inf = info[L]
        rec = dict(L=L, bound=bound, xc=xc, states=st, nmid=nmid, nnz=nnz, rows=inf['rows'],
                   theta=inf['theta'], AL=float(Alo[L]), BL=float(Blo[L]),
                   sec=time.time() - t0, build=tbuild)
        rows.append(rec)
        if verbose:
            print(f"L={L:2d}  mu >= {float(bound):.9f}  x*={xc!r}  states={st:6d}/{nmid:6d} nnz={nnz:7d}"
                  f"  rows={inf['rows']:4d} theta_row={inf['theta']:.4f}"
                  f"  A_L={float(Alo[L]):.3e} B_L={float(Blo[L]):.3e}"
                  f"  build {tbuild:.1f}s total {time.time() - t0:.1f}s", flush=True)
        x = xr
    return rows, tms


# ---------------------------------------------------------------- N-truncation study
def ntrunc(L, Ns, tms=None):
    """Jensen's bound with lengths n <= N vs the point-evaluated bound (N = infinity)."""
    if tms is None:
        tms = [None, None] + [StripTM(l) for l in range(2, L + 1)]
    Nmax = max(Ns)
    # float series b_{n,l}
    bser = [None]
    b1 = np.zeros(Nmax + 1); b1[1] = 1; b1[2:] = 2
    bser.append(b1)
    for l in range(2, L + 1):
        bser.append(tms[l].series_float(Nmax))
    aser = [None]
    for l in range(1, L + 1):
        a = bser[l].copy()
        for k in range(1, l):
            a -= np.convolve(aser[l - k], bser[k])[:Nmax + 1]
        aser.append(a)
    out = {}
    for N in Ns:
        coeff = sum(aser[l][:N + 1] for l in range(1, L + 1))
        # root of sum coeff x^n = 1 by bisection on [0.3, 0.45]
        lo, hi = 0.3, 0.45
        for _ in range(80):
            mid = (lo + hi) / 2
            v = np.polyval(coeff[::-1], mid)
            lo, hi = (mid, hi) if v < 1 else (lo, mid)
        out[N] = 1 / hi
    return out, aser


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--brute', nargs=2, type=int, metavar=('LMAX', 'NMAX'))
    ap.add_argument('--check', nargs=2, type=int, metavar=('LMAX', 'NMAX'))
    ap.add_argument('--bounds', type=int, metavar='LMAX')
    ap.add_argument('--single', nargs=2, type=float, metavar=('L', 'X0'),
                    help='one L only: 2 Newton steps from X0, then certify')
    ap.add_argument('--insertion', type=int, metavar='LMAX')
    ap.add_argument('--row', action='store_true', help='use the row matrix (StripTM)')
    ap.add_argument('--ntrunc', nargs=2, type=int, metavar=('L', 'NMAX'))
    args = ap.parse_args()
    if args.brute:
        lmax, nmax = args.brute
        t0 = time.time()
        b, a = brute_bridges(nmax, lmax)
        for l in range(1, lmax + 1):
            print(f"l={l} b:", [b.get((n, l), 0) for n in range(1, nmax + 1)])
            print(f"l={l} a:", [a.get((n, l), 0) for n in range(1, nmax + 1)])
        print(f"{time.time() - t0:.1f}s")
    if args.check:
        lmax, nmax = args.check
        t0 = time.time()
        b, a = brute_bridges(nmax, lmax)
        tb = time.time() - t0
        ok = True
        Bser = [None, [0, 1] + [2] * (nmax - 1)]
        for l in range(2, lmax + 1):
            Bser.append(StripTM(l).series(nmax))
        for l in range(1, lmax + 1):
            got = Bser[l][1:]
            want = [b.get((n, l), 0) for n in range(1, nmax + 1)]
            print(f"l={l} b TM==brute: {got == want}  {got[:12]}...")
            ok &= got == want
        # irreducible via (R) on exact series
        Aser = [None]
        for l in range(1, lmax + 1):
            s = list(Bser[l])
            for k in range(1, l):
                conv = np.convolve(np.array(Aser[l - k], dtype=object),
                                   np.array(Bser[k], dtype=object))[:nmax + 1]
                s = [s[n] - conv[n] for n in range(nmax + 1)]
            Aser.append(s)
            want = [a.get((n, l), 0) for n in range(1, nmax + 1)]
            print(f"l={l} a (R)==brute: {list(s[1:]) == want}  {list(s[1:])[:12]}...")
            ok &= list(s[1:]) == want
        print('ALL OK' if ok else 'MISMATCH', f'(brute {tb:.1f}s, total {time.time() - t0:.1f}s)')
    if args.bounds:
        bounds(args.bounds, cls=StripTM if args.row else CellTM)
    if args.single:
        L, x0 = int(args.single[0]), args.single[1]
        t0 = time.time()
        tms = [None, None] + [CellTM(l) for l in range(2, L + 1)]
        tb = time.time() - t0
        xr = kesten_root(tms, x0, maxit=2)
        xc = xr * (1 + 1e-9)
        s, Blo, Bhi, Alo, Ahi, info = certify(tms, xc, rtol=1e-12)
        print(f"L={L} states={tms[L].nstates}/{tms[L].nmid} nnz={tms[L].nnz} build {tb:.1f}s")
        print(f"  float root {xr!r} -> 1/x = {1 / xr:.9f}")
        print(f"  certified at x={xc!r}: sum A_l lower = {float(s):.12f}  (>= 1: {s >= 1})")
        if s >= 1:
            print(f"  mu >= {float(floor_dec(1 / Fraction(xc))):.9f}   rows={info[L]['rows']}"
                  f" theta_row={info[L]['theta']:.4f}  total {time.time() - t0:.1f}s")
    if args.insertion:
        print('column-insertion tail (Lemma 6), float evaluation')
        tms = [None, None]
        for L in range(2, args.insertion + 1):
            t0 = time.time()
            tms.append(CellTM(L))
            x0 = kesten_root(tms, 0.40 if L == 2 else x0)
            xi, k, g = insertion_root(tms, L, x0)
            A, _ = marked_irreducible(tms, x0, x0, L)
            print(f"L={L}: Kesten {1 / x0:.9f}  with insertion tail {1 / xi:.9f}"
                  f"  gain {1 / xi - 1 / x0:.2e}  (best k={k}, tail/A_L={g / A[L]:.4f})"
                  f"  {time.time() - t0:.1f}s", flush=True)
    if args.ntrunc:
        L, nmax = args.ntrunc
        tms = [None, None] + [StripTM(l) for l in range(2, L + 1)]
        Ns = sorted(set([3 * L, 4 * L, 6 * L, 8 * L, 10 * L, 15 * L, 20 * L, nmax]))
        Ns = [N for N in Ns if N <= nmax]
        out, _ = ntrunc(L, Ns, tms)
        xr = kesten_root(tms, 0.40)
        print(f"L={L}: point evaluation (N=inf): {1 / xr:.9f}")
        for N in Ns:
            print(f"  N={N:4d} (N/3L={N / (3 * L):5.2f}): {out[N]:.9f}   loss {1 / xr - out[N]:.2e}")


if __name__ == '__main__':
    main()
