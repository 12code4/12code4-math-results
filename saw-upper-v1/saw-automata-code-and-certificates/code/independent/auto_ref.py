#!/usr/bin/env python3
"""auto_ref.py -- independent reference implementation (ledger checker saw-upper, 2026-11-26).

Written from the mathematical definition, without importing or reading the lab's code paths
beyond the spec of the automaton (journal Entries 1, 2, 4).  Pure Python + numpy, exact
certificate in integer / Fraction arithmetic.

Automaton (Ponitz-Tittmann memory automaton with policy choices):
  state  = step word w = (w_0..w_{L-1}) (oldest first) of a walk suffix, up to the lattice
           point group; vertices v_0..v_L with v_L = current endpoint.
  step c = allowed iff v_L + e_c is not one of v_0..v_{L-1}   (memory = visited vertices).
  then append c and trim: while the oldest vertex v of the word has l(v) + dist(v, end) > k
       (l = number of steps from v to the end):
         mode 0 (PT): delete the oldest step;
         mode 1/2   : if the word contains a contractible pattern, contract the oldest (1) /
                      newest (2) one, else delete the oldest step.
       Patterns: Z^d U-turn a,b,-a -> b ; triangular 120-degree pair a,b -> a+b.
  Policy 3: each (state, direction) may use the child of mode 0, 1 or 2.
Every child remembers only visited vertices at their true relative positions, so every SAW is
accepted (Lemma U) and mu <= rho(M) for any policy, and mu <= max_s (Mx)_s/x_s for x > 0 on a
closed set containing the root.

Lumping: canonical form = lexicographic minimum of the step word over the WHOLE point group
(brute force over all group elements; no first-use or fresh-axis shortcut).  All 2d (or 6)
directions are enumerated individually.
"""
import sys, itertools, time
from fractions import Fraction
import numpy as np

# ---------------------------------------------------------------- lattices
def zd_lattice(d):
    dirs = []
    for a in range(d):
        for s in (1, -1):
            v = [0] * d; v[a] = s; dirs.append(tuple(v))
    group = []
    for perm in itertools.permutations(range(d)):
        for signs in itertools.product((0, 1), repeat=d):
            # code 2a+s -> 2 perm[a] + (s xor signs[a])
            g = [0] * (2 * d)
            for a in range(d):
                for s in (0, 1):
                    g[2 * a + s] = 2 * perm[a] + (s ^ signs[a])
            group.append(tuple(g))
    dist = lambda p: sum(abs(t) for t in p)
    neg = [c ^ 1 for c in range(2 * d)]
    return dirs, group, dist, neg

def tri_lattice():
    # cube coordinates, consecutive directions differ by 60 degrees
    dirs = [(1, -1, 0), (1, 0, -1), (0, 1, -1), (-1, 1, 0), (-1, 0, 1), (0, -1, 1)]
    group = []
    for r in range(6):
        group.append(tuple((i + r) % 6 for i in range(6)))
        group.append(tuple((-i + r) % 6 for i in range(6)))
    dist = lambda p: max(abs(t) for t in p)
    neg = [(c + 3) % 6 for c in range(6)]
    return dirs, group, dist, neg

class Auto:
    def __init__(self, lat, k):
        self.lat = lat
        if lat == 'tri':
            self.dirs, self.group, self.dist, self.neg = tri_lattice()
        else:
            self.dirs, self.group, self.dist, self.neg = zd_lattice(int(lat))
        self.k = k
        self.D = len(self.dirs[0])
        self.nd = len(self.dirs)
        self.addv = lambda p, q: tuple(a + b for a, b in zip(p, q))

    def canon(self, w):
        return min(tuple(g[c] for c in w) for g in self.group)

    def find_pattern(self, w, mode):
        idx = []
        if self.lat == 'tri':
            for j in range(len(w) - 1):
                # 120 degrees between consecutive steps: v_j and v_{j+2} adjacent
                p = self.addv(self.dirs[w[j]], self.dirs[w[j + 1]])
                if p in self.dirs: idx.append(j)
        else:
            for j in range(len(w) - 2):
                if w[j + 2] == self.neg[w[j]]: idx.append(j)
        if not idx: return None
        return idx[0] if mode == 1 else idx[-1]

    def contract(self, w, j):
        if self.lat == 'tri':
            p = self.addv(self.dirs[w[j]], self.dirs[w[j + 1]])
            return w[:j] + [self.dirs.index(p)] + w[j + 2:]
        return w[:j] + [w[j + 1]] + w[j + 3:]

    def child(self, w, c, mode):
        # positions relative to current endpoint
        pos = [None] * (len(w) + 1)
        p = tuple([0] * self.D); pos[len(w)] = p
        for j in range(len(w) - 1, -1, -1):
            p = tuple(a - b for a, b in zip(p, self.dirs[w[j]]))
            pos[j] = p
        if self.dirs[c] in pos[:len(w)]:
            return None
        t = list(w) + [c]
        while t:
            old = [0] * self.D
            for s in t:
                for i in range(self.D): old[i] -= self.dirs[s][i]
            if len(t) + self.dist(old) <= self.k:
                break
            if mode:
                j = self.find_pattern(t, mode)
                if j is not None:
                    t = self.contract(t, j); continue
            t = t[1:]
        return self.canon(t)

    def build(self, modes=(0,)):
        root = ()
        index = {root: 0}; states = [root]
        rows = []   # per state: list of (mult, [child idx per mode])
        q = 0
        while q < len(states):
            w = states[q]
            trans = {}
            for c in range(self.nd):
                ch = []
                ok = True
                for m in modes:
                    r = self.child(list(w), c, m)
                    if r is None: ok = False; break
                    if r not in index:
                        index[r] = len(states); states.append(r)
                    ch.append(index[r])
                if not ok: continue
                key = tuple(ch)
                trans[key] = trans.get(key, 0) + 1
            rows.append([(m, list(ch)) for ch, m in trans.items()])
            q += 1
        self.states = states; self.rows = rows
        return len(states)

def matrix(rows, choice):
    """choice[i][t] = index into the child list of transition t of row i."""
    n = len(rows)
    ptr = [0]; col = []; mul = []
    for i, r in enumerate(rows):
        for t, (m, ch) in enumerate(r):
            col.append(ch[choice[i][t]]); mul.append(m)
        ptr.append(len(col))
    return np.array(ptr), np.array(col, dtype=np.int64), np.array(mul, dtype=np.float64)

def matvec(ptr, col, mul, v):
    prod = mul * v[col]
    out = np.zeros(len(ptr) - 1)
    nz = np.diff(ptr) > 0
    sums = np.add.reduceat(prod, ptr[:-1][nz]) if len(prod) else np.zeros(0)
    out[nz] = sums
    return out

def perron(ptr, col, mul, iters=200000, tol=1e-15):
    n = len(ptr) - 1
    v = np.ones(n); lam = 0.0; old = -1
    for it in range(iters):
        w = v + matvec(ptr, col, mul, v)
        mx = w.max(); v = w / mx; lam = mx - 1
        if abs(lam - old) < tol and it > 50: break
        old = lam
    return lam, v

def policy_iterate(rows, nmodes, log=None):
    choice = [[0] * len(r) for r in rows]
    for rnd in range(100):
        ptr, col, mul = matrix(rows, choice)
        lam, v = perron(ptr, col, mul)
        sw = 0
        if nmodes > 1:
            for i, r in enumerate(rows):
                for t, (m, ch) in enumerate(r):
                    cur = choice[i][t]
                    best = cur
                    for a in range(nmodes):
                        if v[ch[a]] < v[ch[best]] * (1 - 1e-12): best = a
                    if best != cur: choice[i][t] = best; sw += 1
        if log: log("  round %d lam %.12f switched %d" % (rnd, lam, sw))
        if sw == 0: return choice, lam, v
    return choice, lam, v

def int_rows(rows, choice):
    introws = []
    for i, r in enumerate(rows):
        d = {}
        for t, (m, ch) in enumerate(r):
            j = ch[choice[i][t]]; d[j] = d.get(j, 0) + m
        introws.append(list(d.items()))
    return introws

def exact_certificate(rows, choice, v, lam):
    """Integer x > 0 on the reachable set R; returns (Fraction max ratio, R, x, introws)."""
    introws = int_rows(rows, choice)
    R = set([0]); st = [0]
    while st:
        i = st.pop()
        for j, m in introws[i]:
            if j not in R: R.add(j); st.append(j)
    S = 1 << 40
    x = {i: int(v[i] * S) + 1 for i in R}
    lp = Fraction(lam) * (1 + Fraction(1, 10**10))
    for _ in range(10000):
        ch = False
        for i in R:
            acc = sum(m * x[j] for j, m in introws[i])
            need = -((-acc * lp.denominator) // lp.numerator)   # ceil(acc / lp)
            if need > x[i]: x[i] = need; ch = True
        if not ch: break
    best = Fraction(0)
    for i in R:
        acc = sum(m * x[j] for j, m in introws[i])
        r = Fraction(acc, x[i])
        if r > best: best = r
    return best, R, x, introws

def check_claim(introws, R, x, claim):
    """exact: x>0, R closed, (Mx)_i <= claim * x_i for all i in R."""
    for i in R:
        if x[i] <= 0: return False
        acc = 0
        for j, m in introws[i]:
            if j not in R: return False
            acc += m * x[j]
        if acc * claim.denominator > claim.numerator * x[i]: return False
    return True

def walk_counts(introws, nmax):
    n = len(introws)
    f = [1] * n; out = []
    for _ in range(nmax):
        f = [sum(m * f[j] for j, m in introws[i]) for i in range(n)]
        out.append(f[0])
    return out

def ceil_dec(fr, digits=10):
    q = -((-fr.numerator * 10**digits) // fr.denominator)
    return "%d.%0*d" % (q // 10**digits, digits, q % 10**digits)

if __name__ == '__main__':
    lat, k, pol = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    t0 = time.time()
    A = Auto(lat, k)
    modes = (0,) if pol == 0 else (0, pol) if pol in (1, 2) else (0, 1, 2)
    n = A.build(modes)
    print("ref lattice %s k %d policy %d states %d" % (lat, k, pol, n), flush=True)
    choice, lam, v = policy_iterate(A.rows, len(modes))
    best, R, x, introws = exact_certificate(A.rows, choice, v, lam)
    plain = [[0] * len(r) for r in A.rows]
    introws0 = int_rows(A.rows, plain)
    print("a_n(plain):", *walk_counts(introws0, min(k, 12)))
    print("a_n(final):", *walk_counts(introws, min(k, 12)))
    print("reachable %d float_lam %.12f" % (len(R), lam))
    print("certified mu <= %d/%d = %s (rounded up)" % (best.numerator, best.denominator, ceil_dec(best)))
    for c in sys.argv[4:]:
        p, q = map(int, c.split('/'))
        print("claim %s: exact check M x <= claim x on R: %s" % (c, check_claim(introws, R, x, Fraction(p, q))))
    print("time %.1fs" % (time.time() - t0))
