"""Independent referee code for Entry 10 (Archimedean upper bounds).  Opus referee, 2026-10-15.

Written without reading pt_lattice_ref.py or archimedean_embed.py.

  python referee_arch.py specs                 # combinatorial check of every src/lattices/*.lat
  python referee_arch.py auto LAT K POLICY DMAX  # own automaton, LAT in {488, 33344}

specs: for each spec, build the periodic graph, take the rotation system from the angles of the
  integer displacements, trace faces in the quotient by N Z^2, and check
  (a) symmetric edge lists, degree;  (b) every facial walk closes in Z^2 (zero net displacement)
  and is a simple cycle;  (c) the cyclic face-size sequence at every class equals the symbol (up to
  rotation/reflection);  (d) Euler characteristic V - E + F = 0 of the quotient (torus);
  (e) the infinite graph is connected (reaches every class and the translates by (N,0), (0,N)).
  (b)-(e) imply: the spec graph is the 1-skeleton of a Z^2-periodic map of the plane whose faces are
  polygons of the symbol's sizes in the symbol's cyclic order at every vertex [proved, see note].

auto: lattice built from its TRUE unit-edge geometry (cell vectors + offsets, edges = unit-distance
  pairs), vertices = (i, j, s) in cell coordinates.  State = (s_cur, tuple of remembered vertices
  relative to the current cell, oldest first).  PT trimming with BFS graph distance, detour
  contraction (oldest / newest), policy iteration and certificate emulating the C procedure, plus an
  independent exact bracket of rho for the final automaton.
"""
import sys, math, os
from collections import deque
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))

# ---------------------------------------------------------------- specs
SYMBOLS = {"4-8-8.lat": (4, 8, 8), "4-6-12.lat": (4, 6, 12), "3-4-6-4.lat": (3, 4, 6, 4),
           "3-3-3-4-4.lat": (3, 3, 3, 4, 4), "3-3-4-3-4.lat": (3, 3, 4, 3, 4),
           "3-3-3-3-6.lat": (3, 3, 3, 3, 6), "honeycomb.lat": (6, 6, 6),
           "kagome36.lat": (3, 6, 3, 6), "3-12-12.lat": (3, 12, 12)}


def same_cyclic(a, b):
    a, b = list(a), list(b)
    if len(a) != len(b):
        return False
    for seq in (b, b[::-1]):
        for r in range(len(seq)):
            if seq[r:] + seq[:r] == a:
                return True
    return False


def read_spec(path):
    tok = open(path).read().split()
    it = iter(int(t) for t in tok)
    N, V = next(it), next(it)
    cls = {}
    for _ in range(V):
        x, y, d = next(it), next(it), next(it)
        cls[(x % N, y % N)] = [(next(it), next(it)) for _ in range(d)]
    return N, cls


def check_spec(fname):
    N, cls = read_spec(os.path.join(HERE, "lattices", fname))
    out = []
    ok = True
    keyof = lambda x, y: (x % N, y % N)
    # (a) symmetry
    for c, ed in cls.items():
        for (dx, dy) in ed:
            nc = keyof(c[0] + dx, c[1] + dy)
            if nc not in cls or (-dx, -dy) not in cls[nc]:
                ok = False; out.append("asymmetric edge %s %s" % (c, (dx, dy)))
        if len(set(ed)) != len(ed):
            ok = False; out.append("repeated edge at %s" % (c,))
    degs = sorted(set(len(e) for e in cls.values()))
    # rotation system: ccw by angle of the integer displacement
    rot = {c: sorted(ed, key=lambda e: math.atan2(e[1], e[0])) for c, ed in cls.items()}
    for c, r in rot.items():
        angs = [math.atan2(e[1], e[0]) for e in r]
        if len(set(angs)) != len(angs):
            ok = False; out.append("collinear edges at %s" % (c,))
    # faces: dart (c, e).  next dart: at head v, take the cw-predecessor of the reverse edge.
    face_of = {}
    faces = []
    for c in cls:
        for e in rot[c]:
            if (c, e) in face_of:
                continue
            fid = len(faces); walk = []; d = (c, e); X = Y = 0; pts = []
            while d not in face_of:
                face_of[d] = fid; walk.append(d)
                (cc, (dx, dy)) = d
                pts.append((X, Y)); X += dx; Y += dy
                v = keyof(cc[0] + dx, cc[1] + dy)
                r = rot[v]; i = r.index((-dx, -dy))
                d = (v, r[(i - 1) % len(r)])
            if d != (c, e) or (X, Y) != (0, 0):
                ok = False; out.append("face does not close: %s" % (walk,))
            if len(set(pts)) != len(pts):
                ok = False; out.append("face not a simple cycle")
            faces.append(len(walk))
    sym = SYMBOLS[fname]
    for c in cls:
        seq = [faces[face_of[(c, e)]] for e in rot[c]]
        if not same_cyclic(seq, sym):
            ok = False; out.append("vertex %s type %s != %s" % (c, seq, sym))
    Vn = len(cls); En = sum(len(e) for e in cls.values()) // 2; Fn = len(faces)
    chi = Vn - En + Fn
    if chi != 0:
        ok = False; out.append("Euler characteristic %d" % chi)
    # (e) connectivity of the infinite graph
    c0 = next(iter(cls))
    seen = {c0}; q = deque([c0]); R = 6 * N
    while q:
        x, y = q.popleft()
        for (dx, dy) in cls[keyof(x, y)]:
            w = (x + dx, y + dy)
            if abs(w[0] - c0[0]) <= R and abs(w[1] - c0[1]) <= R and w not in seen:
                seen.add(w); q.append(w)
    conn = all(any(keyof(*p) == c for p in seen) for c in cls) and \
        (c0[0] + N, c0[1]) in seen and (c0[0], c0[1] + N) in seen
    if not conn:
        ok = False; out.append("not connected")
    hist = {}
    for f in faces:
        hist[f] = hist.get(f, 0) + 1
    print("%-15s N=%d classes=%d deg=%s V-E+F=%d-%d+%d=%d faces/period %s connected=%s  %s"
          % (fname, N, Vn, degs, Vn, En, Fn, chi, dict(sorted(hist.items())), conn,
             "OK" if ok else "FAIL " + "; ".join(out[:5])))
    return ok


# ---------------------------------------------------------------- own lattices (true geometry)
def geometry(name):
    if name == "488":                         # truncated square: squares rotated 45 deg
        a = 1 + math.sqrt(2); h = 1 / math.sqrt(2)
        return (a, 0.0), (0.0, a), [(h, 0.0), (0.0, h), (-h, 0.0), (0.0, -h)]
    if name == "33344":                       # elongated triangular: square rows + triangle rows
        return (1.0, 0.0), (0.5, 1 + math.sqrt(3) / 2), [(0.0, 0.0), (0.0, 1.0)]
    raise SystemExit("unknown lattice")


def build(name):
    a1, a2, off = geometry(name)
    nbr = {s: [] for s in range(len(off))}
    for s, p in enumerate(off):
        for i in range(-2, 3):
            for j in range(-2, 3):
                for t, q in enumerate(off):
                    x = q[0] + i * a1[0] + j * a2[0] - p[0]; y = q[1] + i * a1[1] + j * a2[1] - p[1]
                    d = math.hypot(x, y)
                    if abs(d - 1) < 1e-9:
                        nbr[s].append((i, j, t))
                    elif 1e-9 < d < 1 - 1e-6:
                        raise SystemExit("vertices closer than an edge")
    return nbr, a1, a2, off


def geometry_selfcheck(name, nbr, a1, a2, off):
    """vertex configuration of my own construction, from true angles (sanity of the geometry)."""
    pos = lambda v: (v[0] * a1[0] + v[1] * a2[0] + off[v[2]][0], v[0] * a1[1] + v[1] * a2[1] + off[v[2]][1])
    res = []
    for s in nbr:
        p = pos((0, 0, s))
        rays = sorted(nbr[s], key=lambda e: math.atan2(pos(e)[1] - p[1], pos(e)[0] - p[0]))
        sizes = []
        for k in range(len(rays)):     # face between consecutive rays: walk around it
            u, v = (0, 0, s), rays[k]
            first = (u, v); n = 0
            while True:
                n += 1
                pu, pv = pos(u), pos(v)
                back = math.atan2(pu[1] - pv[1], pu[0] - pv[0])
                cand = [(v[0] + e[0], v[1] + e[1], e[2]) for e in nbr[v[2]]]
                # next = cw-predecessor of the back edge at v
                angs = sorted(cand, key=lambda w: math.atan2(pos(w)[1] - pv[1], pos(w)[0] - pv[0]))
                i = angs.index(u)
                u, v = v, angs[(i - 1) % len(angs)]
                if (u, v) == first or n > 50:
                    break
            sizes.append(n)
        res.append(sizes)
    return res


class Lattice:
    def __init__(self, name):
        self.nbr, a1, a2, off = build(name)
        self.selfcheck = geometry_selfcheck(name, self.nbr, a1, a2, off)
        self.dist = {}

    def adj(self, u, v):
        return (v[0] - u[0], v[1] - u[1], v[2]) in self.nbr[u[2]]

    def bfs(self, s, R):
        d = {(0, 0, s): 0}; q = deque([(0, 0, s)])
        while q:
            u = q.popleft()
            if d[u] >= R:
                continue
            for (i, j, t) in self.nbr[u[2]]:
                w = (u[0] + i, u[1] + j, t)
                if w not in d:
                    d[w] = d[u] + 1; q.append(w)
        self.dist[s] = d

    def gd(self, u, v):              # graph distance (u, v cell coords); BIG if > radius
        return self.dist[u[2]].get((v[0] - u[0], v[1] - u[1], v[2]), 1 << 20)


def make_child(L, K, DMAX, st, e, mode):
    """st = (s, rem) with rem = tuple of (di, dj, t) relative to the current cell (current at (0,0,s)).
    e = (i, j, t) edge.  mode 0 = plain PT, 1 = oldest detour, 2 = newest detour."""
    s, rem = st
    w = e
    if w in rem:
        return None
    path = list(rem) + [(0, 0, s), w]          # p_0 .. p_n, p_n = new current
    while len(path) > 1:
        n = len(path) - 1
        if n + L.gd(path[-1], path[0]) <= K:
            break
        if mode:
            cands = [(j, m) for m in range(2, DMAX + 1) for j in range(0, n - m + 1)
                     if L.adj(path[j], path[j + m])]
            if cands:
                if mode == 1:
                    j, m = min(cands)
                else:
                    j, m = min(cands, key=lambda jm: (-(jm[0] + jm[1]), jm[1]))
                path = path[:j + 1] + path[j + m:]
                continue
        path = path[1:]
    c = path[-1]
    return (c[2], tuple((p[0] - c[0], p[1] - c[1], p[2]) for p in path[:-1]))


def run_auto(name, K, POLICY, DMAX, VALN=0):
    import numpy as np
    L = Lattice(name)
    print("own lattice %s: vertex types from true angles %s" % (name, L.selfcheck))
    for s in L.nbr:
        L.bfs(s, K + 2)
    roots = [(s, ()) for s in sorted(L.nbr)]
    idx = {}; order = []
    def ins(k):
        if k not in idx:
            idx[k] = len(order); order.append(k)
        return idx[k]
    for r in roots:
        ins(r)
    rows = []                                   # per state: list of (pt, alt1, alt2)
    q = 0
    while q < len(order):
        st = order[q]; q += 1
        row = []
        for e in L.nbr[st[0]]:
            c0 = make_child(L, K, DMAX, st, e, 0)
            if c0 is None:
                continue
            i0 = ins(c0); i1 = i2 = i0
            if POLICY in (1, 2):
                i1 = ins(make_child(L, K, DMAX, st, e, POLICY))
            if POLICY == 3:
                i1 = ins(make_child(L, K, DMAX, st, e, 1)); i2 = ins(make_child(L, K, DMAX, st, e, 2))
            row.append([i0, i1, i2])
        rows.append(row)
    nst = len(order); ntr = sum(len(r) for r in rows)
    print("own automaton %s k %d policy %d dmax %d states %d transitions %d" % (name, K, POLICY, DMAX, nst, ntr))
    # validation a_n vs brute force
    if VALN:
        for ri, r in enumerate(roots):
            cnt = [0] * (VALN + 1)
            def bf(path, n):
                cnt[n] += 1
                if n == VALN:
                    return
                u = path[-1]
                for (i, j, t) in L.nbr[u[2]]:
                    w = (u[0] + i, u[1] + j, t)
                    if w not in path:
                        path.append(w); bf(path, n + 1); path.pop()
            bf([(0, 0, r[0])], 0)
            a = [1] * nst; an = []
            for n in range(1, VALN + 1):
                a = [sum(a[t[0]] for t in rows[i]) for i in range(nst)]
                an.append(a[idx[r]])
            print("  class %d a_n(PT) %s c_n %s %s" % (ri, an, cnt[1:],
                  "OK" if all(an[n - 1] == cnt[n] for n in range(1, min(K, VALN) + 1)) else "MISMATCH"))
    # slot arrays (edge order) for C-like summation: w_i = ((v_i + v_c0) + v_c1) + ...
    maxdeg = max(len(r) for r in rows)
    col = [np.full(nst, -1, dtype=np.int64) for _ in range(maxdeg)]
    alt = [np.full(nst, -1, dtype=np.int64) for _ in range(maxdeg)]
    alt2 = [np.full(nst, -1, dtype=np.int64) for _ in range(maxdeg)]
    for i, r in enumerate(rows):
        for k, (a0, a1, a2) in enumerate(r):
            col[k][i] = a0; alt[k][i] = a1; alt2[k][i] = a2
    has = [col[k] >= 0 for k in range(maxdeg)]
    v = np.ones(nst); lam = 0.0; prnd = 0
    def matvec(v):
        w = v.copy()
        for k in range(maxdeg):
            m = has[k]; w[m] = w[m] + v[col[k][m]]
        return w
    while True:
        lamold = -1.0
        for it in range(50000):
            w = matvec(v); mx = w.max(); w = w / mx; v = w; lam = mx - 1.0
            if abs(lam - lamold) < 1e-14 and it > 50:
                break
            lamold = lam
        if not POLICY:
            break
        sw = 0
        for k in range(maxdeg):
            m = has[k]
            for A in ([alt[k]] + ([alt2[k]] if POLICY == 3 else [])):
                c = col[k]
                swap = m & (v[np.where(m, A, 0)] < v[np.where(m, c, 0)] * (1.0 - 1e-12))
                tmp = c[swap].copy(); c[swap] = A[swap]; A[swap] = tmp; sw += int(swap.sum())
        print("policy round %d: lam %.12f switched %d" % (prnd, lam, sw))
        prnd += 1
        if not sw or prnd >= 40:
            break
    succ = [[int(col[k][i]) for k in range(maxdeg) if has[k][i]] for i in range(nst)]
    reach = [False] * nst; stack = [idx[r] for r in roots]
    for i in stack:
        reach[i] = True
    while stack:
        i = stack.pop()
        for j in succ[i]:
            if not reach[j]:
                reach[j] = True; stack.append(j)
    R = [i for i in range(nst) if reach[i]]
    print("reachable states %d" % len(R))
    if POLICY and VALN:
        for ri, r in enumerate(roots):
            a = [1] * nst; an = []
            for n in range(1, VALN + 1):
                a = [sum(a[j] for j in succ[i]) for i in range(nst)]; an.append(a[idx[r]])
            print("  class %d a_n(final policy) %s" % (ri, an))
    # (1) C-emulating certificate
    x = [int(math.floor(float(v[i]) * 1099511627776.0)) + 1 for i in range(nst)]
    LPN = math.ceil(lam * (1.0 + 1e-10) * 1073741824.0)
    passes = 0; ch = True
    while passes < 10000 and ch:
        ch = False
        for i in R:
            acc = sum(x[j] for j in succ[i])
            need = ((acc << 30) + LPN - 1) // LPN
            if need > (1 << 58):
                ch = False; passes = 10000; break
            if need > x[i]:
                x[i] = need; ch = True
        passes += 1
    best = max((Fraction(sum(x[j] for j in succ[i]), x[i]) for i in R))
    def dec_up(fr):
        qq = -((-fr.numerator * 10 ** 10) // fr.denominator)
        return "%d.%010d" % (qq // 10 ** 10, qq % 10 ** 10)
    print("float_lam %.12f" % lam)
    print("emulated certificate (refine_passes %d): mu <= %d/%d = %s (rounded up)"
          % (passes, best.numerator, best.denominator, dec_up(best)))
    # (2) independent exact bracket of rho(final automaton on R): high-accuracy Perron vector by
    #     power iteration with shift, then CW lower/upper ratio with exact integers on x > 0.
    Ridx = {i: k for k, i in enumerate(R)}
    u = np.ones(len(R)); rs = [np.array([Ridx[j] for j in succ[i]], dtype=np.int64) for i in R]
    flat = np.concatenate(rs) if rs else np.zeros(0, dtype=np.int64)
    rowid = np.repeat(np.arange(len(R)), [len(r) for r in rs])
    for _ in range(20000):
        w = np.bincount(rowid, weights=u[flat], minlength=len(R)) + u
        mxu = w.max(); w /= mxu
        if np.max(np.abs(w - u)) < 1e-15:
            u = w; break
        u = w
    xi = [int(u[k] * 2 ** 50) + 1 for k in range(len(R))]
    lam_t = Fraction(float(mxu - 1.0)) * Fraction(10 ** 11 + 1, 10 ** 11)
    for _ in range(200):                     # raise x where (Mx)_i > lam_t x_i (dead ends etc.)
        ch = False
        for k in range(len(R) - 1, -1, -1):
            i = R[k]; acc = sum(xi[Ridx[j]] for j in succ[i])
            need = -((-acc * lam_t.denominator) // lam_t.numerator)
            if need > xi[k]:
                xi[k] = need; ch = True
        if not ch:
            break
    ratios = [Fraction(sum(xi[Ridx[j]] for j in succ[i]), xi[Ridx[i]]) for i in R]
    up = max(ratios)
    # rigorous lower bound: CW min ratio of the principal submatrix on S = {u > 1e-6}
    S = set(k for k in range(len(R)) if u[k] > 1e-6)
    lo = min(Fraction(sum(xi[Ridx[j]] for j in succ[i] if Ridx[j] in S), xi[Ridx[i]])
             for i in R if Ridx[i] in S)
    print("independent CW bracket: %.12f <= rho <= %s" % (float(lo), dec_up(up)))
    return best


if __name__ == "__main__":
    if sys.argv[1] == "specs":
        allok = all([check_spec(f) for f in sorted(SYMBOLS)])
        print("ALL SPECS OK" if allok else "SPEC FAILURE")
    else:
        run_auto(sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]),
                 int(sys.argv[6]) if len(sys.argv) > 6 else 0)
