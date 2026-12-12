"""Independent referee code for the triangular-lattice bridge bound (JOURNAL Entries 12-13).

Opus (adversarial referee), 2026-10-15.  Imports nothing from bridges_tri.{py,c} or referee_tri.py.

Lattice: Z^2 plus the (1,1) diagonal; bridges w.r.t. the first coordinate x.
B_l(x) = 2 * sum over strip paths (columns 0..l-1, start S in column 0, end E in column l-1,
modulo vertical translation) of x^{#vertices}; B_1 = 2x(1+x)/(1-x) in closed form.

Transfer matrix (different encoding from bridges_tri.c):
  * the frontier consists of PROCESSED vertices that still have unprocessed neighbours
    (bridges_tri.c uses unprocessed vertices with received edges);
  * each frontier slot stores the remaining degree r in {0,1,2} that the vertex still needs
    from later edges, and a component label (canonical first-appearance relabelling) with a
    per-component flag S / E (generic union of components: no parentheses, no planarity);
  * vertex v is charged x when it is processed (so a completion carries just 2x; no X label).
Processing order is row-major; v = (c, y) decides its edges to its three EARLIER neighbours
(left (c-1,y), down-left (c-1,y-1), down (c,y-1)), its role (interior: degree 2, S: degree 1 in
column 0, E: degree 1 in column l-1), and how many edges r_v it still needs from later vertices.

Modes:
  brute LMAX N     my own DFS: b_{n,l}, a_{n,l} (irreducible by definition)
  series LMAX N    exact b_{n,l} from this TM
  check LMAX N     series == brute, and (R) a_{n,l} == brute irreducible counts
  point L XHEX     float B_l(x) for l = 2..L at x = float.fromhex(XHEX)
  bounds LMAX      float roots of sum_{l<=L} A_l(x) = 1, L = 1..LMAX (with a Lemma-4-type tail)
"""
import sys
import time
from itertools import combinations

import numpy as np


# ------------------------------------------------------------------ brute force
def brute(lmax, N):
    b = [[0] * (N + 1) for _ in range(lmax + 1)]
    a = [[0] * (N + 1) for _ in range(lmax + 1)]
    D = ((1, 0), (-1, 0), (0, 1), (0, -1), (1, 1), (-1, -1))
    px = [0] * (N + 1)
    py = [0] * (N + 1)
    vis = {(0, 0)}

    def irreducible(n):
        # cut point j (1 <= j < n): max_{i<=j} x_i <= x_j < min_{i>j} x_i
        suf = [0] * (n + 2)
        suf[n] = px[n]
        for i in range(n - 1, -1, -1):
            suf[i] = min(px[i], suf[i + 1])
        pre = px[0]
        for j in range(1, n):
            pre = max(pre, px[j])
            if pre <= px[j] < suf[j + 1]:
                return False
        return True

    def rec(n, mx):
        x, y = px[n], py[n]
        if n >= 1 and x == mx:
            b[x][n] += 1
            if irreducible(n):
                a[x][n] += 1
        if n == N:
            return
        for dx, dy in D:
            nx, ny = x + dx, y + dy
            if nx < 1 or nx > lmax or (nx, ny) in vis:
                continue
            vis.add((nx, ny))
            px[n + 1], py[n + 1] = nx, ny
            rec(n + 1, max(mx, nx))
            vis.discard((nx, ny))

    rec(0, 0)
    return b, a


# ------------------------------------------------------------------ transfer matrix
def canon(slots, flags):
    """slots: list of (r, lab) or None; flags: dict lab -> 'S'/'E'/''.  Returns a hashable key."""
    m = {}
    out = []
    fl = []
    for s in slots:
        if s is None:
            out.append(0)
            continue
        r, lab = s
        if lab not in m:
            m[lab] = len(m) + 1
            fl.append(flags.get(lab, ''))
        out.append(r + 3 * m[lab])
    return (tuple(out), tuple(fl))


def decode(key):
    sl, fl = key
    slots = [None if v == 0 else (v % 3, v // 3) for v in sl]
    flags = {i + 1: f for i, f in enumerate(fl)}
    return slots, flags


def step(key, c, l):
    """Process vertex (c, y).  Slot layout before: [ (0..c-1, y), (c-1, y-1), (c..l-1, y-1) ].
    Returns list of (newkey, occ) and number of completions (each weight 2x)."""
    slots, flags = decode(key)
    present = set(lab for s in slots if s for lab in [s[1]])
    Splaced = any(flags[lb] == 'S' for lb in present)
    Eplaced = any(flags[lb] == 'E' for lb in present)
    earlier = ([c - 1, c] if c >= 1 else []) + [c + 1]
    avail = [i for i in earlier if slots[i] is not None]
    nlater = 3 if c < l - 1 else 1
    out = []
    ncomp = 0
    # unoccupied
    if slots[c] is None:
        out.append((canon(slots[:c] + [None] + slots[c + 1:], flags), 0))
    roles = [(2, '')]
    if c == 0 and not Splaced:
        roles.append((1, 'S'))
    if c == l - 1 and not Eplaced:
        roles.append((1, 'E'))
    NEW = 10 ** 6
    for d, role in roles:
        for e in range(0, min(d, len(avail)) + 1):
            for chosen in combinations(avail, e):
                rv = d - e
                if rv > nlater:
                    continue
                sl = list(slots)
                fl = dict(flags)
                fl[NEW] = role
                lab_v = NEW
                ok = True
                for i in chosen:
                    r, lu = sl[i]
                    if lu == lab_v:          # same component: closes a loop
                        ok = False
                        break
                    f1, f2 = fl[lab_v], fl[lu]
                    if f1 and f2 and f1 == f2:
                        raise AssertionError("two S or two E")
                    merged = ''.join(sorted(f1 + f2))
                    # relabel lu -> lab_v everywhere
                    for j in range(len(sl)):
                        if sl[j] is not None and sl[j][1] == lu:
                            sl[j] = (sl[j][0], lab_v)
                    fl[lab_v] = merged
                    r -= 1
                    sl[i] = (r, lab_v) if r > 0 else None
                if not ok:
                    continue
                # drop slot c ((c-1, y-1)); it must need nothing more
                if sl[c] is not None:
                    continue
                if fl[lab_v] == 'ES':
                    # S and E joined: the walk is complete iff nothing is left open
                    if rv == 0 and all(s is None for s in sl):
                        ncomp += 1
                    continue
                sl[c] = (rv, lab_v) if rv > 0 else None
                # consistency: every component has 2 - (#terminal flags) open ends
                ends = {}
                for s in sl:
                    if s is not None:
                        ends[s[1]] = ends.get(s[1], 0) + s[0]
                for lb, ne in ends.items():
                    want = 2 - len(fl[lb])
                    assert ne == want, (key, c, chosen, role, sl, fl)
                if lab_v not in ends and fl[lab_v] != 'ES':
                    # v's component has no open end left and is not complete -> impossible
                    raise AssertionError("closed component")
                out.append((canon(sl, fl), 1))
    return out, ncomp


def row_end(key, l):
    slots, flags = decode(key)
    if slots[l] is not None:
        return None
    return canon([None] + slots[:l], flags)


class TM:
    def __init__(self, l):
        self.l = l
        zero = canon([None] * (l + 1), {})
        self.zero = zero
        V0 = {zero: 0}
        V0list = [zero]
        done = 0
        # closure of the row-boundary set
        while done < len(V0list):
            frontier = V0list[done:]
            done = len(V0list)
            cur = frontier
            for c in range(l):
                nxt = {}
                for k in cur:
                    moves, _ = step(k, c, l)
                    for nk, _o in moves:
                        if c == l - 1:
                            rk = row_end(nk, l)
                            if rk is not None and rk not in V0:
                                V0[rk] = len(V0list)
                                V0list.append(rk)
                        else:
                            nxt[nk] = 1
                cur = list(nxt)
        # stage sets and transitions
        self.stages = []
        src_set = V0list
        idx = {k: i for i, k in enumerate(src_set)}
        self.n0 = len(V0list)
        self.zi = V0[zero]
        sizes = []
        for c in range(l):
            sizes.append(len(src_set))
            tgt_list = [] if c < l - 1 else V0list
            tgt_idx = {} if c < l - 1 else V0
            S, D, O, C = [], [], [], []
            for i, k in enumerate(src_set):
                moves, nc = step(k, c, l)
                C.extend([i] * nc)
                for nk, o in moves:
                    if c == l - 1:
                        nk = row_end(nk, l)
                        if nk is None:
                            continue
                    j = tgt_idx.get(nk)
                    if j is None:
                        assert c < l - 1
                        j = len(tgt_list)
                        tgt_idx[nk] = j
                        tgt_list.append(nk)
                    S.append(i); D.append(j); O.append(o)
            self.stages.append((np.array(S, dtype=np.int64), np.array(D, dtype=np.int64),
                                np.array(O, dtype=np.int64), np.array(C, dtype=np.int64), len(tgt_list)))
            src_set = tgt_list
        self.sizes = sizes
        self.nnz = sum(len(s[0]) + len(s[3]) for s in self.stages)

    def value(self, x, tol=1e-18, maxrows=5000):
        """float B_l(x) and a Lemma-4-type tail bound (round-to-nearest arithmetic)."""
        f = np.zeros(self.n0)
        f[self.zi] = 1.0
        P = 0.0
        for R in range(maxrows):
            prev = f.copy()
            comp = 0.0
            g = f
            for (S, D, O, C, nt) in self.stages:
                w = np.where(O == 1, x, 1.0) * g[S]
                comp += 2.0 * x * g[C].sum()
                g = np.bincount(D, weights=w, minlength=nt)
            g[self.zi] = 0.0
            f = g
            P += comp
            if R >= 1:
                if not np.isfinite(P) or P > 1e6:
                    raise RuntimeError("divergence")
                mask = f > 0
                if np.all(prev[mask] > 0):
                    th = float(np.max(f[mask] / prev[mask]))
                    if th < 1:
                        tail = comp * th / (1 - th)
                        if tail < tol * P:
                            return P, tail, R + 1, th
        raise RuntimeError("no convergence")  # also raised early on divergence

    def series(self, N):
        f = np.zeros((self.n0, N + 1), dtype=np.int64)
        f[self.zi, 0] = 1
        b = np.zeros(N + 1, dtype=np.int64)
        for R in range(N + 2):
            g = f
            for (S, D, O, C, nt) in self.stages:
                h = np.zeros((nt, N + 1), dtype=np.int64)
                for o in (0, 1):
                    m = O == o
                    contrib = g[S[m]]
                    if o:
                        contrib = np.concatenate([np.zeros((contrib.shape[0], 1), dtype=np.int64), contrib[:, :-1]], axis=1)
                    np.add.at(h, D[m], contrib)
                cs = g[C].sum(axis=0)
                b[1:] += 2 * cs[:-1]
                g = h
            g[self.zi] = 0
            f = g
        return [int(v) for v in b]


def B1(x):
    return 2 * x * (1 + x) / (1 - x)


def kesten(Bs, L):
    A = [0.0] * (L + 1)
    s = 0.0
    for l in range(1, L + 1):
        A[l] = Bs[l] - sum(A[l - k] * Bs[k] for k in range(1, l))
        s += A[l]
    return s, A


def main():
    mode = sys.argv[1]
    t0 = time.time()
    if mode in ('brute', 'check'):
        lmax, N = int(sys.argv[2]), int(sys.argv[3])
        b, a = brute(lmax, N)
        for l in range(1, lmax + 1):
            print("BRUTE", l, *b[l][1:])
        if mode == 'check':
            allok = True
            ser = {1: [0] + [2] + [4] * (N - 1)}
            for l in range(2, lmax + 1):
                ser[l] = TM(l).series(N)
                print("SERIES", l, *ser[l][1:])
            for l in range(1, lmax + 1):
                okb = ser[l][1:] == b[l][1:]
                # (R) on series: a_l = b_l - sum_k a_{l-k} * b_k (power-series product)
                av = {}
                for ll in range(1, l + 1):
                    cur = list(ser[ll])
                    for k in range(1, ll):
                        for i in range(N + 1):
                            if av[ll - k][i]:
                                for j in range(N + 1 - i):
                                    cur[i + j] -= av[ll - k][i] * ser[k][j]
                    av[ll] = cur
                oka = av[l][1:] == a[l][1:]
                print("CHECK l=%d series==brute %s  (R)==irreducible-by-definition %s" % (l, okb, oka))
                allok &= okb and oka
            print("CHECK ALL", "OK" if allok else "FAILED")
    elif mode == 'series':
        lmax, N = int(sys.argv[2]), int(sys.argv[3])
        for l in range(2, lmax + 1):
            print("SERIES", l, *TM(l).series(N)[1:])
    elif mode == 'point':
        L = int(sys.argv[2])
        x = float.fromhex(sys.argv[3])
        print("x =", x.hex(), "B_1 =", repr(B1(x)))
        for l in range(2, L + 1):
            tm = TM(l)
            P, tail, rows, th = tm.value(x)
            print("POINT %d %.17g tail<=%.2e rows=%d theta=%.6f S=%d nnz=%d" % (l, P, tail, rows, th, tm.n0, tm.nnz))
    elif mode == 'bounds':
        Lmax = int(sys.argv[2])
        tms = {l: TM(l) for l in range(2, Lmax + 1)}
        for l in range(2, Lmax + 1):
            print("STATES l=%d S=%d stage sizes=%s nnz=%d" % (l, tms[l].n0, tms[l].sizes, tms[l].nnz))

        def F(x, L):
            Bs = [1.0, B1(x)] + [tms[l].value(x)[0] for l in range(2, L + 1)]
            return kesten(Bs, L)[0]

        Lmin = int(sys.argv[3]) if len(sys.argv) > 3 else 1
        for L in range(1, Lmax + 1):
            if L < Lmin:
                continue
            xa, xb = 1 / 4.150797, 1 / 4.14    # below 1/mu: every B_l converges there
            fa, fb = F(xa, L) - 1, F(xb, L) - 1
            for _ in range(30):            # secant (F is increasing and convex in x)
                xn = xb - fb * (xb - xa) / (fb - fa)
                while True:                # back off if a strip series diverges at xn
                    try:
                        fn = F(xn, L) - 1
                        break
                    except RuntimeError:
                        xn = 0.5 * (xn + xb)
                xa, fa = xb, fb
                xb, fb = xn, fn
                if abs(xb - xa) < 1e-16 * xb:
                    break
            print("BOUND %d root x=%.17g 1/x=%.12f F(root)-1=%.1e" % (L, xb, 1 / xb, fb))
    elif mode == 'cert':
        cert_check(sys.argv[2], sys.argv[3], sys.argv[4:])
    print("# %.1fs" % (time.time() - t0))


# ------------------------------------------------------------------ exact certificate check
def cert_check(certfile, runfile, points):
    """Exact re-verification of a bridges_tri certificate file, cross-checked against the raw
    CERT/LOW lines of the run log.  points: optional 'l:value' float B_l from this TM."""
    from fractions import Fraction as Fr
    Q = lambda h: Fr(float.fromhex(h))
    cert = {}
    xc = None
    for line in open(certfile, encoding='utf-8'):
        t = line.split()
        if line.startswith('x_c ='):
            xc = Q(t[2])
            assert Fr(t[4]) == xc, "x_c hex != stated rational"
        elif t and t[0].isdigit() and int(t[0]) >= 2:
            l = int(t[0])
            if t[2] == '(lower':
                cert[l] = (Q(t[1]), None)
            else:
                cert[l] = (Q(t[1]), (Q(t[2]), Q(t[3]), Q(t[4])))
    L = max(cert)
    # raw lines of the run log (block for this L at this x_c)
    raw = {}
    rech = None
    inblock = False
    for line in open(runfile, encoding='utf-8'):
        t = line.split()
        if not t:
            continue
        if t[0] == 'XC':
            inblock = int(t[1]) == L and Q(t[2]) == xc
        elif inblock and t[0] == 'CERT' and int(t[1]) == L:
            raw[int(t[2])] = (Q(t[3]), (Q(t[4]), Q(t[5]), Q(t[6])))
        elif inblock and t[0] == 'LOW' and int(t[1]) == L:
            raw[int(t[2])] = (Q(t[3]), None)
        elif t[0] == 'RECHECK' and t[1].isdigit() and int(t[1]) == L:
            rech = Q(t[2])
    same = raw == cert
    print("CERTFILE L=%d x_c=%s: certificate lines == raw run lines: %s" % (L, float(xc).hex(), same))
    x = xc
    B1x = 2 * x * (1 + x) / (1 - x)

    def intervals(dl=Fr(0), top=None):
        Blo, Bhi = {1: B1x}, {1: B1x}
        for l in range(2, L + 1):
            lo, up = cert[l]
            Blo[l] = lo * (1 - dl)
            if l == L and top is not None:
                Blo[l] = top * (1 - dl)
            if up is not None:
                P, chi, th = up
                assert th < 1
                Bhi[l] = (P + chi * th / (1 - th)) * (1 + dl)
        return Blo, Bhi

    def ksum(Blo, Bhi):
        Alo, Ahi = {}, {}
        s = Fr(0)
        for l in range(1, L + 1):
            Alo[l] = Blo[l] - sum(Ahi[l - k] * Bhi[k] for k in range(1, l))
            if l < L:
                Ahi[l] = Bhi[l] - sum(max(Alo[l - k], Fr(0)) * Blo[k] for k in range(1, l))
            s += Alo[l]
        return s, Alo, Ahi

    Blo, Bhi = intervals()
    s, Alo, Ahi = ksum(Blo, Bhi)
    print("EXACT sum_{l<=%d} A_l^lo - 1 = %.6e  (>= 0: %s)" % (L, float(s - 1), s >= 1))
    inv = 1 / x
    print("1/x_c = %s = %.15f ; floor9 = %s" % (inv, float(inv), str(Fr(int(inv * 10 ** 9), 10 ** 9))))
    for l in range(1, L + 1):
        w = (Bhi[l] - Blo[l]) / Blo[l] if l in Bhi else None
        print("  l=%2d A_lo=%.15f relwidth(B)=%s" % (l, float(Alo[l]), "%.2e" % float(w) if w is not None else "lower only"))
    if rech is not None:
        s2 = ksum(*intervals(top=rech))[0]
        print("with RECHECK B_%d^lo instead of LOW: sum-1 = %.6e" % (L, float(s2 - 1)))
    # robustness: largest uniform relative perturbation that keeps sum >= 1
    lo_, hi_ = Fr(0), Fr(1, 10 ** 4)
    for _ in range(40):
        m = (lo_ + hi_) / 2
        if ksum(*intervals(dl=m))[0] >= 1:
            lo_ = m
        else:
            hi_ = m
    print("ROBUST: certificate survives an extra uniform relative error of %.3e on every B_l endpoint (l>=2)" % float(lo_))
    for p in points:
        l, v = p.split(':')
        l, v = int(l), Fr(float(v))
        hi = Bhi.get(int(l))
        inside = Blo[l] <= v and (hi is None or v <= hi)
        print("  my B_%d = %.17g in [lo, hi]: %s  (v-lo)/lo=%.2e" % (l, float(v), inside, float((v - Blo[l]) / Blo[l])))


if __name__ == '__main__':
    main()
