"""referee_bridges.py -- independent referee re-implementation of the Kesten bridge bound
(Opus referee of JOURNAL Entries 3 and 6, 2026-10-15).  Imports nothing from bridges_tm.py/.c.

Written from the *definitions* (Jensen 2004 bridges, Lemma 1 strip picture), not from the
cell table of bridges_tm.{py,c}:
  * full-ROW transfer matrix (not cell-by-cell), all 2^(L-1) x 2^L horizontal/up edge choices
    enumerated column by column with only a vertex-degree filter;
  * connectivity by union-find on {row vertices} + {labels of the incoming cut}; loops are
    detected as redundant unions; NO parenthesis encoding, NO planarity assumption (Lemma 3
    is not used: any connectivity pattern is allowed and simply never arises);
  * state = tuple of per-column up-edge labels: 0 none, -1 start strand, -2 end strand,
    k >= 1 arc id (canonical by first appearance);
  * rigorous point evaluation in exact integer fixed point (value = n / 2^PREC) with floor for
    the lower vector and ceil for the upper vector (x is a dyadic double, x^k = m^k / 2^(e k)
    exactly), own Lemma-4 tail check in exact integers, exact Fraction recursion (R).

Modes:
  python referee_bridges.py dfs LMAX NMAX          own brute-force b_{n,l}, a_{n,l} (DFS)
  python referee_bridges.py series LMAX NMAX       own row-TM series vs own DFS
  python referee_bridges.py states LMAX            row-boundary state counts (compare C's S(L))
  python referee_bridges.py cert L XHEX [prec]     rigorous check sum_{l<=L} A_l(x) >= 1 at x
  python referee_bridges.py post CERTFILE          exact re-check of a bridges_cert_L*.txt file
  python referee_bridges.py cmp REF_OUT BT_OUT CLOUD [LX]referee_bridges.c vs bridges_tm.c (kink-position
                                                   state counts; B_l intervals at the production x_c)
"""
import sys, time
from fractions import Fraction


# ------------------------------------------------------------------ brute force (own)
def dfs_counts(lmax, nmax):
    """b[l][n], a[l][n] for 1<=l<=lmax, 1<=n<=nmax.  Walk from (0,0), first step forced to (1,0)
    (x(w_j) > 0 for j >= 1); bridge iff the endpoint attains max x; irreducible iff it is not a
    concatenation of two bridges, tested DIRECTLY from the definition (not via crossings)."""
    b = [[0] * (nmax + 1) for _ in range(lmax + 1)]
    a = [[0] * (nmax + 1) for _ in range(lmax + 1)]
    path = [(0, 0), (1, 0)]
    vis = {(0, 0), (1, 0)}

    def is_bridge(seg):
        x0 = seg[0][0]
        xe = seg[-1][0]
        return all(x0 < p[0] <= xe for p in seg[1:])

    def irreducible(p):
        # reducible iff exists 0<j<n with p[0..j], p[j..n] both bridges
        n = len(p) - 1
        for j in range(1, n):
            if is_bridge(p[:j + 1]) and is_bridge(p[j:]):
                return False
        return True

    def rec():
        n = len(path) - 1
        x, y = path[-1]
        span = x
        if all(q[0] <= x for q in path) and span <= lmax:
            b[span][n] += 1
            if irreducible(path):
                a[span][n] += 1
        if n == nmax:
            return
        for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1)):
            q = (x + dx, y + dy)
            if q[0] < 1 or q[0] > lmax or q in vis:
                continue
            vis.add(q); path.append(q)
            rec()
            path.pop(); vis.discard(q)

    rec()
    return b, a


# ------------------------------------------------------------------ row transfer matrix (own)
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
    """All ways to fill one row above `state`.  Yields ('next', newstate, k) or ('done', None, k),
    k = number of occupied vertices in the row."""
    hasS0 = -1 in state
    hasE0 = -2 in state
    d = [1 if s else 0 for s in state]
    out = []
    h = [0] * max(L - 1, 0)
    u = [0] * L

    def finish():
        occ = [d[j] + u[j] + (h[j - 1] if j > 0 else 0) + (h[j] if j < L - 1 else 0) for j in range(L)]
        uf = UF()
        start = end = None
        for j in range(L):
            if occ[j] == 1:
                if j == 0:
                    start = j
                else:
                    end = j            # j == L-1 by the degree filter
        if start is not None and hasS0:
            return
        if end is not None and hasE0:
            return
        for j in range(L):
            if occ[j]:
                uf.find(('v', j))
            if d[j]:
                if not uf.union(('v', j), ('lab', state[j])):
                    return             # loop
        for j in range(L - 1):
            if h[j]:
                if not uf.union(('v', j), ('v', j + 1)):
                    return             # loop
        comps = {}
        for j in range(L):
            if occ[j]:
                r = uf.find(('v', j))
                c = comps.setdefault(r, {'S': False, 'E': False, 'up': []})
                if u[j]:
                    c['up'].append(j)
                if j == start:
                    c['S'] = True
                if j == end:
                    c['E'] = True
                if d[j] and state[j] == -1:
                    c['S'] = True
                if d[j] and state[j] == -2:
                    c['E'] = True
        k = sum(1 for j in range(L) if occ[j])
        if k == 0:
            return
        done = [c for c in comps.values() if c['S'] and c['E']]
        if done:
            if len(comps) == 1 and not any(u):
                out.append(('done', None, k))
            return
        for c in comps.values():
            # a path component: number of free ends = #up + [S] + [E] must be 2
            if len(c['up']) + c['S'] + c['E'] != 2:
                raise AssertionError('non-path component')
        new = [0] * L
        nxt = 1
        for j in range(L):
            if u[j]:
                c = comps[uf.find(('v', j))]
                if c['S']:
                    new[j] = -1
                elif c['E']:
                    new[j] = -2
                else:
                    if 'id' not in c:
                        c['id'] = nxt
                        nxt += 1
                    new[j] = c['id']
        out.append(('next', tuple(new), k))

    def col(j):
        hl = h[j - 1] if j > 0 else 0
        for hr in ((0, 1) if j < L - 1 else (0,)):
            for uj in (0, 1):
                deg = d[j] + hl + hr + uj
                if deg == 0 or deg == 2 or (deg == 1 and (j == 0 or j == L - 1)):
                    if j < L - 1:
                        h[j] = hr
                    u[j] = uj
                    if j == L - 1:
                        finish()
                    else:
                        col(j + 1)
        if j < L - 1:
            h[j] = 0
        u[j] = 0

    col(0)
    return out


def build(L):
    """BFS from the empty state.  Returns states (list, index 0 = empty), trans[i] = list of
    (j, k), comp[i] = list of k."""
    empty = tuple([0] * L)
    idx = {empty: 0}
    states = [empty]
    trans, comp = [], []
    i = 0
    while i < len(states):
        t, c = [], []
        for kind, ns, k in row_moves(states[i], L):
            if kind == 'done':
                c.append(k)
            else:
                if ns == empty:
                    raise AssertionError('empty state reached')
                if ns not in idx:
                    idx[ns] = len(states)
                    states.append(ns)
                t.append((idx[ns], k))
        trans.append(t)
        comp.append(c)
        i += 1
    return states, trans, comp


def series(L, N):
    states, trans, comp = build(L)
    f = [[0] * (N + 1) for _ in states]
    f[0][0] = 1
    b = [0] * (N + 1)
    for R in range(N + 1):
        g = [[0] * (N + 1) for _ in states]
        for i, vec in enumerate(f):
            if not any(vec):
                continue
            for (j, k) in trans[i]:
                gj = g[j]
                for n in range(N + 1 - k):
                    if vec[n]:
                        gj[n + k] += vec[n]
            for k in comp[i]:
                for n in range(N + 1 - k):
                    b[n + k] += vec[n]
        f = g
    return b


# ------------------------------------------------------------------ rigorous point evaluation
def point_interval(L, x, PREC=600, rtol=Fraction(1, 10 ** 16), maxrows=5000):
    """Rigorous [lo, hi] for B_L(x) (x a dyadic Fraction).  Fixed point n/2^PREC, floor/ceil."""
    states, trans, comp = build(L)
    m, e = x.numerator, x.denominator.bit_length() - 1
    assert x.denominator == 1 << e
    K = L + 1
    Mk = [m ** k for k in range(K + 1)]
    Ek = [e * k for k in range(K + 1)]

    def mul_lo(v, k):
        return (v * Mk[k]) >> Ek[k]

    def mul_hi(v, k):
        return -((-v * Mk[k]) >> Ek[k])

    n = len(states)
    one = 1 << PREC
    lo = [0] * n; hi = [0] * n
    lo[0] = hi[0] = one
    Plo = Phi = 0
    for R in range(maxrows):
        nlo = [0] * n; nhi = [0] * n
        clo = chi = 0
        for i in range(n):
            vl, vh = lo[i], hi[i]
            if vh == 0:
                continue
            for (j, k) in trans[i]:
                nlo[j] += mul_lo(vl, k); nhi[j] += mul_hi(vh, k)
            for k in comp[i]:
                clo += mul_lo(vl, k); chi += mul_hi(vh, k)
        Plo += clo; Phi += chi
        # Lemma 4 (own check): find theta with nhi <= theta * lo componentwise (R >= 1)
        if R >= 1:
            ok = True
            th = Fraction(0)
            for i in range(n):
                if nhi[i] > 0:
                    if lo[i] == 0:
                        ok = False; break
                    r = Fraction(nhi[i], lo[i])
                    if r > th:
                        th = r
            if ok and th < 1:
                tail = Fraction(chi) * th / (1 - th)
                if tail < rtol * Plo:
                    blo = Fraction(Plo, one)
                    bhi = (Fraction(Phi) + tail) / one
                    return blo, bhi, dict(rows=R + 1, theta=float(th), nstates=n - 1,
                                          ntrans=sum(len(t) for t in trans))
        lo, hi = nlo, nhi
    raise RuntimeError('no tail certificate')


def kesten_check(L, x, PREC=600):
    B1 = x * (1 + x) / (1 - x)
    Blo, Bhi, info = {1: B1}, {1: B1}, {}
    for l in range(2, L + 1):
        t0 = time.time()
        Blo[l], Bhi[l], info[l] = point_interval(l, x, PREC)
        info[l]['secs'] = round(time.time() - t0, 1)
    Alo, Ahi = {}, {}
    for l in range(1, L + 1):
        Alo[l] = Blo[l] - sum(Ahi[l - j] * Bhi[j] for j in range(1, l))
        Ahi[l] = Bhi[l] - sum(max(Alo[l - j], 0) * Blo[j] for j in range(1, l))
    return Blo, Bhi, Alo, Ahi, sum(Alo.values()), info


# ------------------------------------------------------------------ certificate file re-check
def post(path):
    X = None
    rows = {}
    with open(path, encoding='utf-8') as fh:
        for line in fh:
            w = line.split()
            if line.startswith('x_c ='):
                X = Fraction(float.fromhex(w[2]))
                num, den = map(int, w[4].split('/'))
                assert X == Fraction(num, den), 'x_c hex != stated fraction'
            elif w and w[0].isdigit() and int(w[0]) >= 2:
                l = int(w[0])
                if w[2] == '(lower':
                    rows[l] = (Fraction(float.fromhex(w[1])), None)
                else:
                    Plo, Phi, chi, th = (Fraction(float.fromhex(s)) for s in w[1:5])
                    assert 0 <= th < 1
                    rows[l] = (Plo, Phi + chi * th / (1 - th))
    L = max(rows)
    assert sorted(rows) == list(range(2, L + 1))
    assert all(rows[l][1] is not None for l in range(2, L)), 'only the top span may be lower-only'
    B1 = X * (1 + X) / (1 - X)
    Blo = {1: B1, **{l: rows[l][0] for l in rows}}
    Bhi = {1: B1, **{l: rows[l][1] for l in rows}}
    Alo, Ahi = {}, {}
    for l in range(1, L + 1):
        Alo[l] = Blo[l] - sum(Ahi[l - j] * Bhi[j] for j in range(1, l))
        if l < L:
            Ahi[l] = Bhi[l] - sum(max(Alo[l - j], 0) * Blo[j] for j in range(1, l))
    s = sum(Alo.values())
    bound = 1 / X
    print(f"{path}: L={L} x_c={X}  sum A_lo - 1 = {float(s - 1):.6e}  ok={s >= 1}")
    print(f"   1/x_c = {bound}  = {float(bound):.12f}; floor9 = {(bound.numerator * 10**9) // bound.denominator}e-9")
    print(f"   1/x_c >= 2.626588456: {bound >= Fraction('2.626588456')};  > Jensen 2.625622: {bound > Fraction('2.625622')}")
    # sensitivity: largest uniform relative shrink of all B lower ends that keeps sum >= 1
    return s


def cmp_c(ref_out, bt_out, cloud, L_x=16):
    """Exact comparison of referee_bridges.c (KINK/PASS lines) with bridges_tm.c: kink-position
    state counts (BTSIZES lines of referee_bt_sizes.c) and B_l intervals at the production x_c
    (CERT lines of span L_x in `cloud`).  Error model of the long-double pass (see the .c header):
    u = 2^-64; every row multiplies each component by a factor in [1-g, 1+g], g = gamma_{M+L};
    the completion sum adds gamma_{Nc+L}; the running sum P adds gamma_{rows}."""
    u = Fraction(1, 2 ** 64)
    gam = lambda n: n * u / (1 - n * u)
    def num(s):
        m, e = s.split('*2^')
        e = int(e)
        return Fraction(int(m)) * (Fraction(2) ** e)
    kink, passes, bts = {}, {}, {}
    xref = None
    for ln in open(ref_out, encoding='utf-8', errors='replace'):
        if ln.startswith('# referee_bridges.c'):
            xref = Fraction(float.fromhex(ln.split('x=')[1].split()[0]))
        w = ln.split('#')[0].split()
        if w and w[0] == 'KINK':
            kink[int(w[1])] = [int(v) for v in w[2:]]
        elif w and w[0] == 'PASS':
            kv = dict(t.split('=', 1) for t in w[2:])
            passes[int(w[1])] = kv
    for ln in open(bt_out, encoding='utf-8', errors='replace'):
        w = ln.split('#')[0].split()
        if w and w[0] == 'BTSIZES':
            bts[int(w[1])] = [int(v) for v in w[2:]]
    allok = True
    for l in sorted(kink):
        m = bts.get(l) == kink[l]
        allok &= m
        print(f"KINK l={l}: referee {kink[l]}\n            bt.c    {bts.get(l)}  identical={m}")
    # production intervals
    C = {}
    seen = False
    for ln in open(cloud, encoding='utf-8', errors='replace'):
        w = ln.split('#')[0].split()
        if not w or len(w) < 3 or w[1] != str(L_x):
            continue
        if w[0] == 'XC':      # only the block computed at exactly the referee's x
            X = Fraction(float.fromhex(w[2])); seen = (X == xref)
            if seen:
                C = {}
        elif seen and w[0] == 'CERT':
            th = Fraction(float.fromhex(w[6]))
            C[int(w[2])] = (Fraction(float.fromhex(w[3])),
                            Fraction(float.fromhex(w[4])) + Fraction(float.fromhex(w[5])) * th / (1 - th))
        elif seen and w[0] == 'LOW':
            C[int(w[2])] = (Fraction(float.fromhex(w[3])), None)
    assert C, 'no production block at the referee x'
    print(f"production block: span {L_x} at x_c = {float(xref).hex()} (exact match)")
    for l in sorted(passes):
        kv = passes[l]
        rows, M, Lv, Nc = int(kv['rows']), int(kv['M']), int(kv['L']), int(kv['Nc'])
        P, c, th = num(kv['P']), num(kv['c']), num(kv['th'])
        R = rows - 1
        g, gc, gp = gam(M + Lv), gam(Nc + Lv), gam(rows)
        Blo = P / ((1 + gp) * (1 + gc) * (1 + g) ** R)
        Phi = P / ((1 - gp) * (1 - gc) * (1 - g) ** R)
        theta = th / (1 - u) * (1 + g) ** R / (1 - g) ** (R + 1)
        assert theta < 1, (l, float(theta))
        cR = c / ((1 - gc) * (1 - g) ** R)
        Bhi = Phi + cR * theta / (1 - theta)
        clo, chi = C[l]
        if chi is None:
            ov = Blo <= Bhi and clo <= Bhi
            note = f"C lower only {float(clo)!r}; C_lo <= referee_hi: {clo <= Bhi}"
        else:
            ov = max(Blo, clo) <= min(Bhi, chi)
            note = f"C [{float(clo)!r}, {float(chi)!r}] relw {float((chi - clo) / clo):.1e}"
        allok &= ov
        print(f"B_{l}(x_c): referee [{float(Blo)!r}, {float(Bhi)!r}] relw {float((Bhi - Blo) / Blo):.1e} "
              f"(M={M}, rows={rows}); {note}; overlap={ov}; |P^-C_lo|/P={float(abs(P - clo) / P):.1e}")
    print('CMP', 'ALL OK' if allok else 'MISMATCH')
    return allok


def main():
    mode = sys.argv[1]
    if mode == 'cmp':
        sys.exit(0 if cmp_c(sys.argv[2], sys.argv[3], sys.argv[4], int(sys.argv[5]) if len(sys.argv) > 5 else 16) else 1)
    if mode == 'dfs':
        lmax, nmax = int(sys.argv[2]), int(sys.argv[3])
        b, a = dfs_counts(lmax, nmax)
        for l in range(1, lmax + 1):
            print('b', l, b[l][1:]); print('a', l, a[l][1:])
    elif mode == 'series':
        lmax, nmax = int(sys.argv[2]), int(sys.argv[3])
        t0 = time.time()
        bb, aa = dfs_counts(lmax, nmax)
        ok = True
        ser = {1: [0] + [1] + [2] * (nmax - 1)}   # span 1: straight stub then up/down, b_{n,1}=2 (n>=2)
        ok &= ser[1][1:] == bb[1][1:]
        for l in range(2, lmax + 1):
            ser[l] = series(l, nmax)
            m = ser[l][1:] == bb[l][1:]
            ok &= m
            print(f"l={l}: row-TM b == DFS: {m}  {ser[l][1:12]}")
        # (R) on series vs DFS irreducible counts
        A = {}
        for l in range(1, lmax + 1):
            s = list(ser[l])
            for j in range(1, l):
                for n in range(nmax + 1):
                    s[n] -= sum(A[j][i] * ser[l - j][n - i] for i in range(n + 1))
            A[l] = s
            m = s[1:] == aa[l][1:]
            ok &= m
            print(f"l={l}: (R) a == DFS irreducible (definition): {m}  {s[1:14]}")
        print('SERIES', 'ALL OK' if ok else 'MISMATCH', f'{time.time() - t0:.1f}s')
    elif mode == 'states':
        for L in range(2, int(sys.argv[2]) + 1):
            t0 = time.time()
            st, tr, cp = build(L)
            print(f"L={L}: states (incl. empty) {len(st)}  row transitions {sum(len(t) for t in tr)}  "
                  f"completions {sum(len(c) for c in cp)}  {time.time() - t0:.1f}s", flush=True)
    elif mode == 'cert':
        L = int(sys.argv[2]); x = Fraction(float.fromhex(sys.argv[3]))
        prec = int(sys.argv[4]) if len(sys.argv) > 4 else 600
        t0 = time.time()
        Blo, Bhi, Alo, Ahi, s, info = kesten_check(L, x, prec)
        for l in range(1, L + 1):
            print(f"l={l}: B in [{float(Blo[l]):.17g}, {float(Bhi[l]):.17g}] relw {float((Bhi[l]-Blo[l])/Blo[l]):.1e}  "
                  f"Blo.hex={float(Blo[l]).hex()}  A_lo={float(Alo[l]):.15e}  {info.get(l, '')}")
        print(f"L={L} x={sys.argv[3]}: sum A_lo - 1 = {float(s - 1):.6e}  ok={s >= 1}  1/x={float(1/x):.12f}  "
              f"{time.time() - t0:.1f}s")
    elif mode == 'post':
        for p in sys.argv[2:]:
            post(p)


if __name__ == '__main__':
    main()
