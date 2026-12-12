# hall20 REFERENCE implementation (pure Python, exact integers) of the window-free Hall certificate at one (n, M).
# Written independently of cert.c (own sieve, own divisor search, own max-flow = Edmonds-Karp on a capacity matrix).
# See notes.md sections 2-4 for the statements and proofs. Output: one line per (n, M) with counts and a SHA-256
# over the canonical list of checked value sets that are not strong, with the index of the first passing test.
#
# usage: python3 ref.py n M mask [n M mask ...]      or      python3 ref.py -f worklist_file [stride offset]
import sys
from fractions import Fraction
from math import gcd, isqrt

def lcm(a, b): return a // gcd(a, b) * b
def cdiv(a, b): return -(-a // b)

# ---------------- data ----------------
def spf_table(N):
    spf = list(range(N + 1))
    for p in range(2, isqrt(N) + 1):
        if spf[p] == p:
            for q in range(p * p, N + 1, p):
                if spf[q] == q: spf[q] = p
    return spf
_SPF = [[]]
def spf(N):
    if len(_SPF[0]) <= N: _SPF[0] = spf_table(max(2 * N, 1000))
    return _SPF[0]

def factorize(d, sp):
    f = []
    while d > 1:
        p = sp[d]; e = 0
        while d % p == 0: d //= p; e += 1
        f.append((p, e))
    return f

def gplus(n, M):
    """G+ = {d : M/(2n-1) < d <= M, P+(d) <= 2n-2, Omega(d) >= 3, floor(M/(d/P+(d))) <= 2n-2}  (superset of GS(M; 2n-2))."""
    sp = spf(M); r = 2 * n - 2; out = []
    for d in range(M // (r + 1) + 1, M + 1):
        f = factorize(d, sp)
        P = max(p for p, e in f)
        if P > r or sum(e for p, e in f) < 3: continue
        if M // (d // P) >= r + 1: continue
        out.append((d, f))
    return out

def hard_pieces(n, M, d, f):
    divs = [1]
    for p, e in f: divs = [x * p ** k for x in divs for k in range(e + 1)]
    beta = min(x for x in divs if 2 * n * x > M)
    c = d // beta
    return (beta, c) if 2 * n * c > M else (beta,)

class Data:
    def __init__(s, n, M):
        s.n, s.M = n, M
        G = gplus(n, M)
        s.nG = len(G)
        T1 = {}; edges = {}; e2big = {}
        for d, f in G:
            h = hard_pieces(n, M, d, f)
            for x in set(h): T1[x] = T1.get(x, 0) + 1
            if len(h) == 2:
                y, z = min(h), max(h)
                edges[(y, z)] = edges.get((y, z), 0) + 1
                for x in set(h):
                    if x >= 2 * n: e2big[x] = e2big.get(x, 0) + 1
        s.T1, s.edges = T1, edges
        s.small = sorted(x for x in T1 if x < 2 * n)
        s.big = sorted(x for x in T1 if x >= 2 * n)
        s.mu = [T1[b] for b in s.big]
        s.e = [e2big.get(b, 0) for b in s.big]
        s.Etot = sum(s.e)
        s.L = [M // b for b in s.big]
        nb = len(s.big)
        s.o = [[cdiv(M, lcm(s.big[i], s.big[j])) if i != j else 0 for j in range(nb)] for i in range(nb)]

    def TE(s, V):
        """T(V) = #elements with a hard piece in V; E2(V) = #elements with two hard-piece instances in V."""
        Vs = set(V); t = sum(s.T1[x] for x in Vs); e2 = 0
        for (y, z), c in s.edges.items():
            if y in Vs and z in Vs:
                e2 += c
                if y != z: t -= c
        return t, e2

# ---------------- min cut (Edmonds-Karp on a dense matrix) ----------------
def min_quad(a, o):
    """min over subsets R of sum_{i in R} a_i - sum_{i<j in R} o_ij  (o_ij >= 0 integers); via one s-t min cut."""
    m = len(a)
    if m == 0: return 0
    N = m + 2; S, T = m, m + 1
    cap = [[0] * N for _ in range(N)]
    ap = list(a); const = 0
    for i in range(m):
        for j in range(i + 1, m):
            w = o[i][j]
            if w:
                ap[j] -= w; cap[j][i] += w        # -w x_i x_j = -w x_j + w x_j (1 - x_i): edge j -> i
    for i in range(m):
        if ap[i] >= 0: cap[i][T] += ap[i]
        else: const += ap[i]; cap[S][i] += -ap[i]
    flow = 0
    while True:
        par = [-1] * N; par[S] = S; q = [S]
        for u in q:
            if u == T: break
            row = cap[u]
            for v in range(N):
                if row[v] > 0 and par[v] < 0: par[v] = u; q.append(v)
        if par[T] < 0: break
        f = None; v = T
        while v != S:
            u = par[v]; f = cap[u][v] if f is None else min(f, cap[u][v]); v = u
        v = T
        while v != S:
            u = par[v]; cap[u][v] -= f; cap[v][u] += f; v = u
        flow += f
    return const + flow

THETAS_F = [Fraction(0), Fraction(1, 2), Fraction(1)]
THETAS_C = [Fraction(k, 4) for k in range(5)]
ETAS_C = [Fraction(0), Fraction(1, 8), Fraction(1, 4), Fraction(1, 2), Fraction(1)]

class Cert:
    def __init__(s, D):
        s.D = D; s.n = D.n; s.M = D.M; s.phi = {}
    def phistar(s, theta, t):
        """Phi*_theta(t) = min_R sum_R (L_i - t - theta mu_i - e_i) - sum o, scaled by 2 (theta in {0,1/2,1})."""
        key = (theta, t)
        if key not in s.phi:
            D = s.D; sc = 2
            a = [int(sc * (D.L[i] - t - theta * D.mu[i] - D.e[i])) for i in range(len(D.big))]
            oo = [[sc * x for x in row] for row in D.o]
            s.phi[key] = Fraction(min_quad(a, oo), sc)
        return s.phi[key]
    def test(s, W, UW, TV, E2V):
        """returns 'S', 'F', 'C' or 'X' (not certified) for the value set with minimal small values W."""
        D = s.D; n, M = s.n, s.M
        E2p = min(n, E2V)
        if UW >= n + E2p + D.Etot: return 'S'
        # fast decoupled test (P = all classes)
        if len(W) <= 2:
            Ew = 0
            for w in W:
                for b in D.big: Ew += cdiv(M, lcm(b, w)) - 1
            for th in THETAS_F:
                val = s.phistar(th, len(W)) - Ew + UW - th * TV - (1 - th) * n - E2p
                if val >= 0: return 'F'
        # cut grid with P = {i : l_i >= 1}
        ell = [D.L[i] - sum(cdiv(M, lcm(D.big[i], w)) for w in W) for i in range(len(D.big))]
        P = [i for i in range(len(D.big)) if ell[i] >= 1]
        Q = [i for i in range(len(D.big)) if ell[i] < 1]
        OP = sum(D.o[i][j] for i in P for j in P if i != j)
        need = n + E2p + D.Etot - UW
        X = 1
        lo, hi = 1, max(1, need + OP + 1)          # least X >= 1 with X^2 >= need (X + OP)
        while lo < hi:
            mid = (lo + hi) // 2
            if mid * mid >= need * (mid + OP): hi = mid
            else: lo = mid + 1
        Xs = lo
        mumQ = sum(D.mu[i] for i in Q); eQ = sum(D.e[i] for i in Q)
        for th in THETAS_C:
            for et in ETAS_C:
                sc = 32
                a = [int(sc * ((1 + et) * ell[i] - th * D.mu[i] - D.e[i])) for i in P]
                oo = [[sc * D.o[i][j] for j in P] for i in P]
                const = UW - th * TV - (1 - th) * n - E2p - th * mumQ - eQ - et * (Xs - 1)
                if Fraction(min_quad(a, oo), sc) + const >= 0: return 'C'
        return 'X'

def fnv(text):
    h = 0xcbf29ce484222325
    for ch in text.encode():
        h ^= ch; h = (h * 0x100000001b3) & 0xFFFFFFFFFFFFFFFF
    return '%016x' % h

# ---------------- enumeration ----------------
def run(n, M, mask):
    D = Data(n, M); C = Cert(D)
    sm = D.small; s = len(sm); idx = {v: i for i, v in enumerate(sm)}
    L = [M // v for v in sm]
    cnt = {'S': 0, 'F': 0, 'C': 0, 'X': 0}
    log = []; fails = []
    def rec(kind, W, V, UW):
        TV, E2V = D.TE(V)
        r = C.test(W, UW, TV, E2V)
        cnt[r] += 1
        if r != 'S': log.append('%s:%s:%s:%s' % (kind, ','.join(map(str, W)), ','.join(map(str, sorted(V))), r))
        if r == 'X': fails.append((kind, tuple(W), tuple(sorted(V))))
    if mask & 1: rec('X6', [], [], 0)
    for v in sm:
        if (mask & 2 and v * v > M) or (mask & 4 and v * v <= M): rec('V1', [v], [v], M // v)
    if mask & 8:
        for v in sm:
            for w in sm:
                if w > v and w % v == 0: rec('D2c', [v], [v, w], M // v)
    if mask & 16:
        for i in range(s):
            for j in range(i + 1, s):
                v, w = sm[i], sm[j]
                if w % v == 0: continue
                UW = L[i] + max(0, L[j] - cdiv(M, lcm(v, w)))
                if UW >= n + 3 + D.Etot: cnt['S'] += 1; continue     # E2({v,w}) <= 3
                rec('D2n', [v, w], [v, w], UW)
    nodes = 0
    if mask & 32:
        nodes = bb(D, C, cnt, log, fails)
    h = '%016x' % (sum(int(fnv(x), 16) for x in log) & 0xFFFFFFFFFFFFFFFF)   # order-independent
    return dict(n=n, M=M, mask=mask, G=D.nG, small=s, big=len(D.big), Etot=D.Etot, S=cnt['S'], F=cnt['F'],
                C=cnt['C'], X=cnt['X'], nodes=nodes, hash=h, fails=fails[:5])

def bb(D, C, cnt, log, fails):
    """all antichains W of small values (increasing order); value set V = U(W) (all small multiples of W);
    checked when |V| >= 3; subtree pruned when LB(W) >= n + min(n, E2(V) + F) + Etot (F: future E2 bound)."""
    n, M = D.n, D.M; sm = D.small; s = len(sm); idx = {v: i for i, v in enumerate(sm)}
    L = [M // v for v in sm]; rM = isqrt(M)
    up = [[idx[k * v] for k in range(1, 2 * n) if k * v < 2 * n and k * v in idx] for v in sm]
    part = [[] for _ in range(s)]          # partners z (index) of y as smaller piece, with multiplicity
    adj = [[] for _ in range(s)]           # undirected incidence (edge id)
    E = []
    for (y, z), c in D.edges.items():
        if y in idx and z in idx:
            for _ in range(c):
                eid = len(E); E.append((idx[y], idx[z]))
                part[idx[y]].append(idx[z]); adj[idx[y]].append(eid)
                if z != y: adj[idx[z]].append(eid)
    deg = [len(p) for p in part]
    suf = [0] * (s + 1)
    for i in range(s - 1, -1, -1): suf[i] = suf[i + 1] + (deg[i] if sm[i] <= rM else 0)
    nodes = [0]
    def F_bound(inV, start):
        f = suf[start]
        for y in inV:
            if sm[y] <= rM: f += sum(1 for z in part[y] if z >= start)
        return f
    def dfs(W, inV, LB, e2, start):
        nodes[0] += 1
        if W and len(inV) >= 3:
            Vv = [sm[i] for i in inV]
            TV, E2V = D.TE(Vv)
            assert E2V == e2
            r = C.test([sm[i] for i in W], LB, TV, E2V)
            cnt[r] += 1
            if r != 'S': log.append('CNT:%s:%s:%s' % (','.join(str(sm[i]) for i in W), ','.join(map(str, sorted(Vv))), r))
            if r == 'X': fails.append(('CNT', tuple(sm[i] for i in W), tuple(sorted(Vv))))
        if LB >= n + min(n, e2 + F_bound(inV, start)) + D.Etot: return
        for j in range(start, s):
            x = sm[j]
            if any(x % sm[w] == 0 for w in W): continue
            add = L[j] - sum(cdiv(M, lcm(x, sm[w])) for w in W)
            new = [u for u in up[j] if u not in inV]
            nv = inV | frozenset(new)
            de = 0; seen = set()
            for u in new:
                for eid in adj[u]:
                    if eid in seen: continue
                    y, z = E[eid]
                    if y in nv and z in nv: de += 1; seen.add(eid)
            dfs(W + [j], nv, LB + max(0, add), e2 + de, j + 1)
    dfs([], frozenset(), 0, 0, 0)
    return nodes[0]

def fmt(r):
    return ('%(n)d\t%(M)d\t%(mask)d\tG=%(G)d small=%(small)d big=%(big)d Etot=%(Etot)d S=%(S)d F=%(F)d C=%(C)d X=%(X)d '
            'nodes=%(nodes)d hash=%(hash)s' % r) + ('' if not r['X'] else '\tFAILS=%s' % r['fails'])

if __name__ == '__main__':
    a = sys.argv[1:]
    if a[0] == '-f':
        stride = int(a[2]) if len(a) > 2 else 1; off = int(a[3]) if len(a) > 3 else 0
        for k, line in enumerate(open(a[1])):
            if k % stride != off: continue
            n, M, mask = map(int, line.split()[:3])
            print(fmt(run(n, M, mask)), flush=True)
    else:
        v = list(map(int, a))
        for n, M, mask in zip(v[::3], v[1::3], v[2::3]): print(fmt(run(n, M, mask)), flush=True)
