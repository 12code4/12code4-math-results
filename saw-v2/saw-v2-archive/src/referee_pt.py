"""referee_pt.py -- independent referee re-implementation of the PT automaton with policy
alternatives (Opus referee of JOURNAL Entries 2 and 4, 2026-10-15).

Written from the spec in JOURNAL Entries 2/4, NOT from pt_auto.c's data structures:
  * memory = tuple of step indices (oldest first) in *this file's own* direction numbering;
  * geometry is done on vectors (no code arithmetic like c^1 or (a+2) mod 6):
      - U-turn (Z^d):          step j+2 == -(step j)                -> replace steps j..j+2 by step j+1
      - triangle shortcut (tri): step j + step j+1 is a lattice unit -> replace both by their sum
  * graph distance: L1 on Z^d, BFS on the triangular lattice (no closed formula);
  * point group generated from integer matrices (signed permutations; tri: rotation+reflection),
    closure computed, acting on direction indices;
  * canonical form = lexicographic minimum over the WHOLE group (C uses first-use normal form);
  * every direction is enumerated (no 'fresh axis with multiplicity' shortcut);
  * certificate in exact integers / Fractions.

Modes:
  python referee_pt.py build  LAT K POLICY      lumped build + policy iteration + exact certificate
  python referee_pt.py unlumped LAT K POLICY N  non-lumped automaton (no symmetry) vs lumped: a_n, rho
  python referee_pt.py saw LAT K N              every child of every SAW prefix (n<=N) is a set of visited vertices
  python referee_pt.py canon LAT K              C's first-use canonical form induces the same partition;
                                                fresh-axis children are all equivalent (C's multiplicity trick)
  python referee_pt.py cert FILE LAT K POLICY P/Q   check a pt_auto.c certificate file with OUR transitions
  python referee_pt.py decimals FILE...         every 'certified mu <= p/q = d' line has d >= p/q
LAT = z2 | z3 | z4 | z6 | tri.   POLICY: 0 = PT, 1 = PT|oldest, 2 = PT|newest, 3 = PT|oldest|newest.
"""
import sys, itertools, math, re, random, time
from fractions import Fraction
from collections import deque
import numpy as np

# ---------------------------------------------------------------- lattices
def zd_lattice(d):
    dirs = []
    for sgn in (1, -1):                      # own numbering: +e_0..+e_{d-1}, -e_0..-e_{d-1}
        for a in range(d):
            v = [0] * d; v[a] = sgn; dirs.append(tuple(v))
    mats = []
    for perm in itertools.permutations(range(d)):
        for sg in itertools.product((1, -1), repeat=d):
            mats.append([[sg[i] if perm[i] == j else 0 for j in range(d)] for i in range(d)])
    return dirs, mats, None

def tri_lattice():
    # triangular lattice in a basis: neighbours (1,0),(0,1),(1,-1) and negatives
    dirs = [(1, 0), (0, 1), (1, -1), (-1, 0), (0, -1), (-1, 1)]
    # embedding e1 -> (1,0), e2 -> (1/2, sqrt3/2); 60-degree rotation: e1 -> e2, e2 -> e2 - e1
    R = [[0, -1], [1, 1]]                    # columns are images of e1, e2
    S = [[1, 1], [0, -1]]                    # reflection fixing e1: e2 -> e1 - e2
    def mul(A, B): return [[sum(A[i][t] * B[t][j] for t in range(2)) for j in range(2)] for i in range(2)]
    group = {((1, 0), (0, 1))}
    frontier = [[[1, 0], [0, 1]]]
    while frontier:
        A = frontier.pop()
        for G in (R, S):
            C = mul(G, A); key = tuple(map(tuple, C))
            if key not in group: group.add(key); frontier.append(C)
    assert len(group) == 12, len(group)
    return dirs, [list(map(list, g)) for g in group], 'tri'

class Lattice:
    def __init__(self, name):
        self.name = name
        if name == 'tri': self.dirs, mats, _ = tri_lattice()
        else: self.dirs, mats, _ = zd_lattice(int(name[1:]))
        self.d = len(self.dirs[0]); self.nd = len(self.dirs)
        self.index = {v: i for i, v in enumerate(self.dirs)}
        self.neg = [self.index[tuple(-x for x in v)] for v in self.dirs]
        self.perms = []
        for M in mats:
            p = []
            for v in self.dirs:
                w = tuple(sum(M[i][j] * v[j] for j in range(self.d)) for i in range(self.d))
                assert w in self.index, (M, v, w)       # M is a lattice automorphism
                p.append(self.index[w])
            self.perms.append(tuple(p))
        assert len(set(self.perms)) == len(self.perms)
        self._dist = {}
        if name == 'tri': self._bfs(40)
        # sum of two directions -> direction index (or None); used for the triangle shortcut
        self.sum2 = [[self.index.get(tuple(a + b for a, b in zip(self.dirs[i], self.dirs[j])))
                      for j in range(self.nd)] for i in range(self.nd)]
    def _bfs(self, R):
        o = (0,) * self.d; self._dist[o] = 0; q = deque([o])
        while q:
            p = q.popleft(); dp = self._dist[p]
            if dp == R: continue
            for v in self.dirs:
                w = tuple(a + b for a, b in zip(p, v))
                if w not in self._dist: self._dist[w] = dp + 1; q.append(w)
    def dist(self, p):
        if self.name == 'tri': return self._dist[p]
        return sum(abs(a) for a in p)
    def canon(self, steps):
        return min(tuple(p[s] for s in steps) for p in self.perms)

# ---------------------------------------------------------------- automaton rules
def child(lat, K, steps, e, rule):
    """Child memory of memory `steps` under direction e; rule in {'pt','old','new'}.
    Returns None if e steps onto a remembered vertex.  Raw (non-canonical) tuple."""
    dv = lat.dirs; d = lat.d
    # positions of remembered vertices relative to the current endpoint (excluding the endpoint)
    pos = set(); cur = [0] * d
    for s in reversed(steps):
        cur = [c - x for c, x in zip(cur, dv[s])]; pos.add(tuple(cur))
    if dv[e] in pos: return None
    t = list(steps) + [e]
    while t:
        old = [0] * d
        for s in t: old = [o - x for o, x in zip(old, dv[s])]
        if len(t) + lat.dist(tuple(old)) <= K: break
        if rule != 'pt':
            js = []
            if lat.name == 'tri':
                js = [j for j in range(len(t) - 1) if lat.sum2[t[j]][t[j + 1]] is not None]
            else:
                js = [j for j in range(len(t) - 2) if t[j + 2] == lat.neg[t[j]]]
            if js:
                j = js[0] if rule == 'old' else js[-1]
                if lat.name == 'tri': t = t[:j] + [lat.sum2[t[j]][t[j + 1]]] + t[j + 2:]
                else: t = t[:j] + [t[j + 1]] + t[j + 3:]
                continue
        t.pop(0)
    return tuple(t)

RULES = {0: ('pt',), 1: ('pt', 'old'), 2: ('pt', 'new'), 3: ('pt', 'old', 'new')}

# ---------------------------------------------------------------- lumped build
def build(lat, K, policy, canon=None):
    canon = canon or lat.canon
    rules = RULES[policy]
    idx = {(): 0}; order = [()]; slots = []     # slot = (state, direction, [child per rule])
    memo = {}
    q = 0
    while q < len(order):
        s = order[q]
        for e in range(lat.nd):
            opts = []
            for r in rules:
                c = child(lat, K, s, e, r)
                if c is None: break
                cc = memo.get(c)
                if cc is None: cc = memo[c] = canon(c)
                if cc not in idx: idx[cc] = len(order); order.append(cc)
                opts.append(idx[cc])
            if opts: slots.append((q, e, opts))
        q += 1
    return order, idx, slots

def power(N, rows, cols, tol=1e-14):
    v = np.ones(N); lamold = -1.0
    for it in range(100000):
        w = v + np.bincount(rows, weights=v[cols], minlength=N)
        mx = w.max(); v = w / mx; lam = mx - 1.0
        if abs(lam - lamold) < tol and it > 50: break
        lamold = lam
    return lam, v

def policy_iterate(N, slots, max_rounds=60):
    rows = np.array([s[0] for s in slots], dtype=np.int64)
    opts = [s[2] for s in slots]
    choice = [0] * len(slots)
    for rnd in range(max_rounds):
        cols = np.array([o[c] for o, c in zip(opts, choice)], dtype=np.int64)
        lam, v = power(N, rows, cols)
        sw = 0
        for i, o in enumerate(opts):
            best = choice[i]
            for c in range(len(o)):
                if v[o[c]] < v[o[best]] * (1 - 1e-12): best = c
            if best != choice[i]: choice[i] = best; sw += 1
        if sw == 0: break
    return lam, v, choice, rnd

def certify(N, slots, choice, v, lam):
    """Exact Collatz-Wielandt certificate on the states reachable from the root."""
    adj = [[] for _ in range(N)]
    for (s, e, o), c in zip(slots, choice): adj[s].append(o[c])
    reach = [False] * N; reach[0] = True; st = [0]
    while st:
        i = st.pop()
        for j in adj[i]:
            if not reach[j]: reach[j] = True; st.append(j)
    x = [int(math.floor(a * 2 ** 40)) + 1 for a in v]
    lp = Fraction(lam) * Fraction(10 ** 10 + 1, 10 ** 10)
    for _ in range(200):                      # refinement x <- max(x, ceil(Mx/lam'))
        ch = False
        for i in range(N):
            if not reach[i]: continue
            need = -((-sum(x[j] for j in adj[i]) * lp.denominator) // lp.numerator)
            if need > x[i]: x[i] = need; ch = True
        if not ch: break
    best = Fraction(0)
    for i in range(N):
        if reach[i] and adj[i]:
            r = Fraction(sum(x[j] for j in adj[i]), x[i])
            if r > best: best = r
    assert all(x[i] > 0 for i in range(N))
    return best, sum(reach)

def counts(N, slots, choice, n):
    adj = [[] for _ in range(N)]
    for (s, e, o), c in zip(slots, choice): adj[s].append(o[c])
    v = [1] * N; out = []
    for _ in range(n):
        v = [sum(v[j] for j in adj[i]) for i in range(N)]; out.append(v[0])
    return out

def saw_counts(lat, n):
    out = [0] * (n + 1)
    o = (0,) * lat.d; vis = {o}
    def rec(p, m):
        out[m] += 1
        if m == n: return
        for v in lat.dirs:
            w = tuple(a + b for a, b in zip(p, v))
            if w not in vis: vis.add(w); rec(w, m + 1); vis.discard(w)
    rec(o, 0)
    return out[1:]

def ceil_dec(fr, places=10):
    q = -((-fr.numerator * 10 ** places) // fr.denominator)
    return f"{q // 10 ** places}.{q % 10 ** places:0{places}d}"

def cmd_build(L, K, P):
    lat = Lattice(L); t0 = time.time()
    order, idx, slots = build(lat, K, P)
    N = len(order)
    lam, v, choice, rnd = policy_iterate(N, slots)
    cert, nr = certify(N, slots, choice, v, lam)
    line = (f"{L} k={K} policy={P} states={N} reachable={nr} rounds={rnd} float={lam:.12f} "
            f"certified<= {ceil_dec(cert)} ({cert.numerator}/{cert.denominator})")
    if P == 0:
        nn = min(K, 9 if L != 'z6' else 6)
        a = counts(N, slots, choice, nn); c = saw_counts(lat, min(nn, 7 if L in ('z3', 'tri', 'z4') else 6 if L == 'z6' else 10))
        ok = a[:len(c)] == c
        line += f" a_n={a} c_n(brute,n<={len(c)})={'OK' if ok else 'MISMATCH ' + str(c)}"
    print(line, f"[{time.time() - t0:.1f}s]", flush=True)
    return lam, cert

# ---------------------------------------------------------------- non-lumped check
def cmd_unlumped(L, K, P, Nn):
    """Lumped automaton (with its policy) vs the same automaton without symmetry reduction:
    the lumped policy is lifted to raw memories via a group element g with g.w = canon(w)."""
    lat = Lattice(L)
    order, idx, slots = build(lat, K, P)
    N = len(order)
    lam, v, choice, _ = policy_iterate(N, slots)
    ch = {(s, e): o[c] for (s, e, o), c in zip(slots, choice)}
    chr_ = {(s, e): RULES[P][c] for (s, e, o), c in zip(slots, choice)}
    # raw automaton
    ridx = {(): 0}; rorder = [()]; radj = []; q = 0
    while q < len(rorder):
        w = rorder[q]
        imgs = [(tuple(p[s] for s in w), p) for p in lat.perms]
        cw, g = min(imgs)
        si = idx[cw]; row = []
        for e in range(lat.nd):
            ge = g[e]
            if (si, ge) not in chr_:
                assert child(lat, K, w, e, 'pt') is None; continue
            c = child(lat, K, w, e, chr_[(si, ge)])
            assert c is not None
            assert idx[lat.canon(c)] == ch[(si, ge)], "lifted child not in the predicted orbit"
            if c not in ridx: ridx[c] = len(rorder); rorder.append(c)
            row.append(ridx[c])
        radj.append(row); q += 1
    NR = len(rorder)
    a_l = counts(N, slots, choice, Nn)
    v2 = [1] * NR; a_r = []
    for _ in range(Nn):
        v2 = [sum(v2[j] for j in radj[i]) for i in range(NR)]; a_r.append(v2[0])
    rows = np.array([i for i in range(NR) for j in radj[i]], dtype=np.int64)
    cols = np.array([j for i in range(NR) for j in radj[i]], dtype=np.int64)
    lam_r, _ = power(NR, rows, cols)
    print(f"{L} k={K} policy={P}: lumped states {N}, raw states {NR}; a_n equal for n<={Nn}: {a_l == a_r}; "
          f"rho lumped {lam:.12f} raw {lam_r:.12f}", flush=True)
    if a_l != a_r: print(" lumped", a_l, "\n raw   ", a_r)

# ---------------------------------------------------------------- children are visited vertices
def cmd_saw(L, K, Nmax, seed=1):
    lat = Lattice(L); rng = random.Random(seed); d = lat.d
    checked = [0]
    def absverts(mem, endp):
        out = set(); cur = list(endp)
        for s in reversed(mem):
            cur = [c - x for c, x in zip(cur, lat.dirs[s])]; out.add(tuple(cur))
        out.add(tuple(endp)); return out
    def rec(p, vis, mem, m):
        if m == Nmax: return
        for e, v in enumerate(lat.dirs):
            w = tuple(a + b for a, b in zip(p, v))
            if w in vis: continue
            kids = {r: child(lat, K, mem, e, r) for r in ('pt', 'old', 'new')}
            vis.add(w)
            for r, c in kids.items():
                assert c is not None, "a SAW step was forbidden"
                assert absverts(c, w) <= vis, ("forgot-to-visited violated", r, mem, e)
                checked[0] += 1
            rec(w, vis, kids[rng.choice(('pt', 'old', 'new'))], m + 1)   # random policy along the walk
            vis.discard(w)
    o = (0,) * d; rec(o, {o}, (), 0)
    print(f"{L} k={K}: all children (pt/old/new) of all SAW prefixes up to n={Nmax} are sets of visited "
          f"vertices and no SAW step is forbidden ({checked[0]} checks)", flush=True)

# ---------------------------------------------------------------- C's canonical form + fresh-axis trick
def c_firstuse(lat, steps):
    """pt_auto.c's Z^d normal form re-expressed in this file's numbering: axes relabelled by
    first use, first use of each axis positive.  Returns a tuple of (axis, sign)."""
    m = {}; out = []
    for s in steps:
        v = lat.dirs[s]; a = next(i for i, x in enumerate(v) if x); sg = v[a]
        if a not in m: m[a] = (len(m), sg)
        na, s0 = m[a]; out.append((na, sg * s0))
    return tuple(out)

def cmd_canon(L, K):
    lat = Lattice(L); assert L != 'tri'
    for P in (0, 3):
        order, idx, slots = build(lat, K, P)
        part = {}
        for s in order:
            for p in lat.perms:
                img = tuple(p[x] for x in s)
                f = c_firstuse(lat, img)
                part.setdefault(f, set()).add(idx[lat.canon(img)])
        bad = [f for f, S in part.items() if len(S) > 1]
        nf = len({c_firstuse(lat, s) for s in order})
        # fresh-axis trick: for each state, all directions on axes not used by the state give
        # equivalent children under every rule
        fresh_bad = 0; nchk = 0
        for s in order:
            used = {next(i for i, x in enumerate(lat.dirs[t]) if x) for t in s}
            fresh = [e for e in range(lat.nd) if next(i for i, x in enumerate(lat.dirs[e]) if x) not in used]
            for r in RULES[P]:
                cl = {lat.canon(child(lat, K, s, e, r)) for e in fresh}
                nchk += 1
                if len(cl) > 1: fresh_bad += 1
        print(f"{L} k={K} policy={P}: {len(order)} orbits; first-use forms of orbit members: "
              f"{len(part)} distinct, {len(bad)} split across orbits; first-use classes = orbits: "
              f"{nf == len(order)}; fresh-axis non-equivalent: {fresh_bad}/{nchk}", flush=True)

# ---------------------------------------------------------------- check a pt_auto.c certificate
C_TRI = [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)]   # pt_auto.c's tri directions
def c_decode(key, bits):
    out = []; m = (1 << bits) - 1
    while key: out.append((key & m) - 1); key >>= bits
    return out[::-1]

def cmd_cert(fname, L, K, P, frac):
    """Use ONLY the x-vector from pt_auto.c's cert file.  For every state reachable from the root
    when every (state, direction) takes the allowed child (rule set of POLICY) with the smallest x,
    check sum_e x(child) <= lam * x(state) exactly.  This certifies lam for an automaton built by
    THIS file's rules (valid by Lemma U for any choice function)."""
    lat = Lattice(L); p_, q_ = map(int, frac.split('/')); lam = Fraction(p_, q_)
    xs = {}; bits = None
    for line in open(fname):
        if line.startswith('#'):
            bits = int(re.search(r'(\d+) bits', line).group(1)); continue
        if not line.strip(): continue
        k_, x_ = line.split(); steps = c_decode(int(k_), bits)
        if L == 'tri': mine = tuple(lat.index[C_TRI[c]] for c in steps)
        else:
            vs = []
            for c in steps:
                v = [0] * lat.d; v[c // 2] = -1 if c % 2 else 1; vs.append(lat.index[tuple(v)])
            mine = tuple(vs)
        cs = lat.canon(mine)
        assert cs not in xs, "two C states in one orbit (lumping not a partition)"
        xs[cs] = int(x_)
    rules = RULES[P]
    seen = {()}; st = [()]; worst = Fraction(0); n = 0; memo = {}
    while st:
        s = st.pop(); tot = 0; n += 1
        for e in range(lat.nd):
            best = None
            for r in rules:
                c = child(lat, K, s, e, r)
                if c is None: break
                cc = memo.get(c)
                if cc is None: cc = memo[c] = lat.canon(c)
                if cc not in xs: raise SystemExit(f"child {cc} missing from C's state set")
                if best is None or xs[cc] < xs[best]: best = cc
            if best is None: continue
            tot += xs[best]
            if best not in seen: seen.add(best); st.append(best)
        r_ = Fraction(tot, xs[s])
        if r_ > worst: worst = r_
    ok = worst <= lam
    print(f"cert {fname.split('/')[-1]} {L} k={K} policy={P}: C states {len(xs)}, reachable under argmin-x "
          f"{n}; max (Mx)_s/x_s = {float(worst):.12f} <= C's lam {p_}/{q_} ({float(lam):.12f}): {ok}", flush=True)
    return ok

def cmd_decimals(files):
    pat = re.compile(r'certified mu <= (\d+)/(\d+) = (\d+)\.(\d+)')
    nbad = n = 0
    for f in files:
        for line in open(f, encoding='utf-8', errors='replace'):
            m = pat.search(line)
            if not m: continue
            n += 1
            fr = Fraction(int(m.group(1)), int(m.group(2)))
            dec = Fraction(int(m.group(3) + m.group(4)), 10 ** len(m.group(4)))
            if not (dec >= fr and dec - fr < Fraction(1, 10 ** len(m.group(4)))):
                nbad += 1; print("BAD", f, line.strip())
    print(f"decimals: {n} certified lines checked, {nbad} not correctly rounded up")

if __name__ == '__main__':
    a = sys.argv[1:]
    if a[0] == 'build': cmd_build(a[1], int(a[2]), int(a[3]))
    elif a[0] == 'unlumped': cmd_unlumped(a[1], int(a[2]), int(a[3]), int(a[4]))
    elif a[0] == 'saw': cmd_saw(a[1], int(a[2]), int(a[3]))
    elif a[0] == 'canon': cmd_canon(a[1], int(a[2]))
    elif a[0] == 'cert': cmd_cert(a[1], a[2], int(a[3]), int(a[4]), a[5])
    elif a[0] == 'decimals': cmd_decimals(a[1:])
