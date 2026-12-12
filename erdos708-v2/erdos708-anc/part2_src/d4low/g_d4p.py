# d4low guards on real GS(M; 2n-2) for the new inequalities of row D4P (note: notes/d4low-claude-2026-12-04.md, s. 5).
# Exact integers / Fractions (roots M^(1/3), eta via mpmath at 50 digits with relative slack 1e-30).  Imports the lab's
# gscore.py read-only.  Configurations: 4-antichains V of small values (tau, 2n) of GS(M; 2n-2) (<= NV per M), big-class
# families (all, 3 random subsets), 5 windows.  rho(.) = Lemma VVs table vvs_q4.txt; s-grid 4 + j/20.
#  S1  t(V) = sum max/v <= y_V / y_o                                  (spread of the minimal values vs the piece variable)
#  S2  R(V) <= rho(least grid s >= t(V))  and  <= rho(least grid s >= y_V/y_o)          (Lemma VVs as used)
#  S3  per-piece cap: |U_V ∩ I| > (1 - rho_j/2) y_V - 10,  rho_j = rho(s_{j+1}), s_j <= y_V/y_o < s_{j+1}
#  S4  k_lo_j: k = |U_V ∩ I| + 1 > (1 - rho_j/2) Y_j - 9,  Y_j = s_j y_o
#  S5  whole per-piece Case 1 bound (C1Q steps 1-5 with lower end Y_j and rho_j):
#      sum d^2 < Lambda* + max( g_tau(Y_j) + rho_j Y_j ,  g_m0(Y_j) + min(c_V (k + 9), rho_j Y_{j+1}) ),
#      g_t(y) = F_t(A(B - y), A(B - y) + 2y), F_t(Y, Z) = Y^2/t^2 + 7Y/t + 12 + Y t (Z - t)/M, B = Lambda* + 4,
#      t in {tau, M^(1/3)}, A = 1 + eta (needs M >= (24/49) n^2 and r >= 1; r = 0 checked with Y = 0 too)
# usage: g_d4p.py n1,n2,.. nM CLO CHI NV seed
import sys, random, math, itertools
from fractions import Fraction as F
from mpmath import mp, mpf, cbrt, sqrt
mp.dps = 50
sys.dont_write_bytecode = True
sys.path.insert(0, '/path/to/erdos-708/src/hall_dec3')
from gscore import gs_list
ns = [int(x) for x in sys.argv[1].split(',')]; nM = int(sys.argv[2]); CLO = F(sys.argv[3]); CHI = F(sys.argv[4])
NV = int(sys.argv[5]); random.seed(int(sys.argv[6]))
RH = {}
for ln in open('/path/to/erdos-708/results/hall_dec3/d4low/vvs_q4.txt'):
    if ln[0] != '#': a, b = ln.split()[:2]; RH[F(a)] = F(b)
GRID = sorted(RH)
def rho_up(x):                      # rho at the least grid point >= x (6/7 beyond the table)
    for s in GRID:
        if s >= x: return RH[s]
    return F(6, 7)
def piece(x):                       # j with s_j <= x < s_{j+1}, s_j = 4 + j/20
    j = int((x - 4) * 20)
    while 4 + F(j + 1, 20) <= x: j += 1
    while 4 + F(j, 20) > x: j -= 1
    return j
EPS = mpf(10) ** -30
tests = {}; fails = {}; worst = {}; npts = 0
def chk(nm, ok, info=None, ratio=None):
    tests[nm] = tests.get(nm, 0) + 1
    if ratio is not None: worst[nm] = max(worst.get(nm, float(ratio)), float(ratio))
    if not ok:
        fails[nm] = fails.get(nm, 0) + 1
        if fails[nm] <= 3: print('FAIL', nm, info, flush=True)
def cnt(p, x, M): return (x + M) // p - x // p
def q(x): return mpf(x.numerator) / x.denominator if isinstance(x, F) else mpf(x)
def lcm(a, b): return a // math.gcd(a, b) * b
def union_count(mods, x, M):
    tot = 0
    for k in range(1, len(mods) + 1):
        for S in itertools.combinations(mods, k):
            l = 1
            for m in S: l = lcm(l, m)
            tot += (-1) ** (k + 1) * cnt(l, x, M)
    return tot
for n in ns:
    lo, hi = math.ceil(CLO * n * n), math.ceil(CHI * n * n) - 1
    Ms = sorted(set(lo + ((hi - lo) * j) // max(1, nM - 1) for j in range(nM)))
    for M in Ms:
        if 49 * M < 24 * n * n: continue
        npts += 1
        G = gs_list(M, 2 * n - 2); tau = F(M, 2 * n); yo = F(M, 2 * n - 1)
        small = set(); big = {}
        for a in G:
            b = next(d for d in range(1, a + 1) if a % d == 0 and d > tau); c = a // b
            if b < 2 * n:
                small.add(b)
                if c > tau: small.add(c)
            else:
                p = next(p for p in range(2, b + 1) if b % p == 0); big[b] = b // p
        sm = sorted(small)
        quads = [t for t in itertools.combinations(sm, 4) if all(t[j] % t[i] for i in range(4) for j in range(i + 1, 4))]
        if len(quads) > NV: quads = random.sample(quads, NV)
        bigs = sorted(big)
        Mf = mpf(M); kmx = n + 1; sig = sqrt(Mf / kmx); m0 = cbrt(Mf); X = 1 / m0
        A = 1 + min(1 / sig, X / (1 - X))
        fams = [list(bigs)] + [random.sample(bigs, random.randint(1, len(bigs))) for _ in range(3)] if bigs else [[]]
        fams.append([])
        wins = [0, -1, -(M // 2), random.randrange(10 ** 9), random.randrange(10 ** 12)]
        for V in quads:
            yV = sum(F(M, v) for v in V); tV = sum(F(max(V), v) for v in V); x = yV / yo
            chk('S1 t(V) <= y_V/y_o', tV <= x, (n, M, V))
            RV = sum(F(2, lcm(V[i], V[j])) for i in range(4) for j in range(i + 1, 4)) / sum(F(1, v) for v in V)
            chk('S2 R(V) <= rho(t(V)) <= rho(y_V/y_o)', RV <= rho_up(tV) <= rho_up(x), (n, M, V), ratio=RV / rho_up(x))
            j = piece(x); sj = 4 + F(j, 20); rj = rho_up(sj + F(1, 20)); Yj = sj * yo; Yj1 = (sj + F(1, 20)) * yo
            pairs = [(V[i], V[k]) for i in range(4) for k in range(i + 1, 4)]
            mVV = 2 * sum((F(M, lcm(v, w)) for v, w in pairs), F(0))
            for fam in fams:
                r = len(fam); ys = [F(M, b) for b in fam]
                cls = list(fam) + list(V)
                for xw in wins:
                    UV = union_count(list(V), xw, M); k = UV + 1
                    if fam is fams[0]:
                        chk('S3 |U_V ∩ I| > (1 - rho_j/2) y_V - 10', UV > (1 - rj / 2) * yV - 10, (n, M, V, xw), ratio=((1 - rj / 2) * yV - 10) / UV)
                        chk('S4 k > (1 - rho_j/2) Y_j - 9', k > (1 - rj / 2) * Yj - 9, (n, M, V, xw))
                    Ls = [cnt(b, xw, M) for b in fam]; Lam = sum(Ls); LV = sum(cnt(v, xw, M) for v in V); Lst = Lam + LV
                    pc = sum(cnt(lcm(a, b), xw, M) for a in cls for b in cls if a != b)
                    B = q(Lst + 4)
                    def g(t, y):
                        Yb = A * (B - y); return Yb ** 2 / t ** 2 + 7 * Yb / t + 12 + Yb * t * (Yb + 2 * y - t) / Mf
                    gm = max(g(q(tau), q(Yj)) + q(rj * Yj), g(m0, q(Yj)) + min(q(F(3, 2) * (k + 9)), q(rj * Yj1)))
                    chk('S5 sum d^2 < Lambda* + max per-piece g', Lst + pc < (Lst + gm) * (1 + EPS), (n, M, V, fam, xw),
                        ratio=(Lst + pc) / (Lst + gm))
print('g_d4p: n=%s, %d values of M per n in [%s n^2, %s n^2): %d (n, M) points' % (sys.argv[1], nM, CLO, CHI, npts))
for k in sorted(tests):
    print('  %-48s tests %8d  fails %d%s' % (k, tests[k], fails.get(k, 0), ('  max ratio %.4f' % worst[k]) if k in worst else ''))
print('TOTAL tests %d, failures %d' % (sum(tests.values()), sum(fails.values())))
