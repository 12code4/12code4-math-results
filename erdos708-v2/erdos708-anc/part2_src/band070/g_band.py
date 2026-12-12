# band070 guards on real GS(M; 2n-2) for the D3L row and Lemma HS3L (note: notes/band070-claude-2026-12-04.md).
# Exact integers/Fractions for window counts, gcd masses, densities; roots (M^(1/3), eta) via mpmath at 50 digits with
# relative slack 1e-30.  Imports the lab's gscore.py read-only.  Configurations: antichain triples V = {v1 < w2 < w3} of
# small values (tau, 2n) of GS(M; 2n-2) (<= 15 per M), families of big classes (all, 4 random subsets), 5 windows.
# Tests (each a proved inequality of the note; a failure would refute a step):
#  H1  HS3L: |U0_V ∩ [1, a*]| >= 3, >= 4 if v1^2 <= M (under a* >= 2n-1, M^2 >= 8n(2n-1)^2); no pair vw <= M if v1^2 > M
#  H2  window loss: |U_V ∩ I| >= |U0_V| - 3
#  V1  each pair: M/lcm(v, w) <= (y_v + y_w)/5;  sum of the 3 pair overlaps < 3 + (2/5) y_V
#  V2  |U_V ∩ I| > (3/5) y_V - 6        V3 (K3)  |U_V ∩ I| > (8/3) M / w3 - 7
#  C1  ordered gcd mass (big-big, big-V both orders) <= sum s_i y_i (Z - y_i)/M <= sum q(y_i)/M,  Z = Y + 2 y_V
#  C2  pair counts (all ordered pairs of the r+3 classes) <= (r+3)(r+2) + gcd mass + 2 sum_{V pairs} M/lcm
#  C3  chord: (r+3)(r+2) + sum q/M <= max_t F_t, F_t = Y^2/t^2 + 5Y/t + 6 + Y t (Z - t)/M  (t in {tau, M^(1/3)}; Z >= 3 tau)
#  C4  Lambda < Lambda* + 3 - y_V; Y < (1+eta) Lambda; whole Case 1: sum d^2 < Lambda* + max(g_tau(y_m), g_m0(y_m) + (4/3)(k+5)),
#      k = |U_V ∩ I| + 1, g_t(y) = F_t(A(B-y), A(B-y) + 2y) [+ (4/5) y for t = tau], B = Lambda* + 3   (only M >= 0.64 n^2)
#  D1  delta_i := density of t avoiding all d_iv = v/gcd(v, beta_i) >= 4/15, every d_iv >= 2
#  D2  hybrid spare: |S_i \ U_V| - mu_i >= a_i s_i - lam sum_v G_iv - E (mu_i = number of GS elements with big piece beta_i),  E = 4 lam + 8 (1 - lam)
#  D3  overlaps |S_i' ∩ S_j'| <= min(a_i, a_j) G_ij + U,  U = lam + 8 (1 - lam)
#  D4  per-class WZ: sum_{i<j} min(a_i,a_j) G_ij + lam sum_i sum_v G_iv <= sum_i a_i s_i y_i (Z_rho - y_i)/(2M), Z_rho = Y + 2 rho y_V
# usage: g_band.py n1,n2,.. nM CLO CHI seed
import sys, random, math, itertools
from fractions import Fraction as F
from mpmath import mp, mpf, cbrt, sqrt
mp.dps = 50
sys.dont_write_bytecode = True
sys.path.insert(0, '/path/to/erdos-708/src/hall_dec3')
from gscore import gs_list
ns = [int(x) for x in sys.argv[1].split(',')]; nM = int(sys.argv[2]); CLO = F(sys.argv[3]); CHI = F(sys.argv[4])
random.seed(int(sys.argv[5]) if len(sys.argv) > 5 else 20261204)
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
def union_count(mods, x, M):          # |{t in (x, x+M] : some m | t}| by inclusion-exclusion
    tot = 0
    for k in range(1, len(mods) + 1):
        for S in itertools.combinations(mods, k):
            l = 1
            for m in S: l = lcm(l, m)
            tot += (-1) ** (k + 1) * cnt(l, x, M)
    return tot
def avoid_density(mods):
    tot = F(1)
    for k in range(1, len(mods) + 1):
        for S in itertools.combinations(mods, k):
            l = 1
            for m in S: l = lcm(l, m)
            tot += F((-1) ** k, l)
    return tot
def in_astar(a, n, M): return a * a * (2 * n - 1) ** 2 * 2 * n <= M ** 3   # a <= a*
for n in ns:
    lo, hi = math.ceil(CLO * n * n), math.ceil(CHI * n * n) - 1
    Ms = sorted(set(lo + ((hi - lo) * j) // max(1, nM - 1) for j in range(nM)))
    for M in Ms:
        npts += 1
        G = gs_list(M, 2 * n - 2); tau = F(M, 2 * n)
        small = set(); big = {}; cof = {}
        for a in G:
            b = next(d for d in range(1, a + 1) if a % d == 0 and d > tau); c = a // b
            if b < 2 * n:
                small.add(b)
                if c > tau: small.add(c)
            else:
                p = next(p for p in range(2, b + 1) if b % p == 0); big[b] = b // p; cof.setdefault(b, []).append(c)
        sm = sorted(small)
        trip = [t for t in itertools.combinations(sm, 3) if all(t[j] % t[i] for i in range(3) for j in range(i + 1, 3))]
        if len(trip) > 15: trip = random.sample(trip, 15)
        bigs = sorted(big)
        Mf = mpf(M); kmx = n + 1; sig = sqrt(Mf / kmx); m0 = cbrt(Mf); X = 1 / m0
        eta = min(1 / sig, X / (1 - X)); A = 1 + eta
        ym = F(3 * M, 2 * n - 1)
        fams = [list(bigs)] + [random.sample(bigs, random.randint(1, len(bigs))) for _ in range(4)] if bigs else [[]]
        wins = [0, -1, -(M // 2), random.randrange(10 ** 9), random.randrange(10 ** 12)]
        hs = in_astar(2 * n - 1, n, M) and M * M >= 8 * n * (2 * n - 1) ** 2
        for V in trip:
            v1, w2, w3 = V; yV = sum(F(M, v) for v in V)
            if hs:
                U0a = sum(1 for a in range(1, 2 * n * n + 1) if in_astar(a, n, M) and any(a % v == 0 for v in V))
                chk('H1 |U0 ∩ [1,a*]| >= 3 (4 if v1^2 <= M)', U0a >= (4 if v1 * v1 <= M else 3), (n, M, V))
                if v1 * v1 > M: chk('H1 no pair vw <= M when v1^2 > M', all(v * w > M for v in V for w in V), (n, M, V))
            U0 = sum(M // v for v in V) - sum(M // lcm(V[i], V[j]) for i in range(3) for j in range(i + 1, 3)) + M // lcm(lcm(v1, w2), w3)
            pairs = [(V[i], V[j]) for i in range(3) for j in range(i + 1, 3)]
            for v, w in pairs:
                chk('V1 M/lcm <= (y_v + y_w)/5', F(M, lcm(v, w)) <= (F(M, v) + F(M, w)) / 5, (n, M, v, w))
            for x in wins:
                UV = union_count(list(V), x, M)
                chk('H2 |U_V ∩ I| >= |U0_V| - 3', UV >= U0 - 3, (n, M, V, x))
                ov = sum(cnt(lcm(v, w), x, M) for v, w in pairs)
                chk('V1 pair overlaps < 3 + (2/5) y_V', ov < 3 + F(2, 5) * yV, (n, M, V, x), ratio=ov / (3 + F(2, 5) * yV))
                chk('V2 |U_V| > (3/5) y_V - 6', UV > F(3, 5) * yV - 6, (n, M, V, x))
                chk('V3 K3 |U_V| > (8/3) M/w3 - 7', UV > F(8, 3) * F(M, w3) - 7, (n, M, V, x))
            for fam in fams:
                r = len(fam); ys = [F(M, b) for b in fam]; Y = sum(ys, F(0)); Z = Y + 2 * yV
                mBB = sum((F(M * math.gcd(a, b), a * b) for a in fam for b in fam if a != b), F(0))
                mBV = 2 * sum((F(M * math.gcd(b, v), b * v) for b in fam for v in V), F(0))
                mVV = 2 * sum((F(M, lcm(v, w)) for v, w in pairs), F(0))
                mid = sum((F(big[b]) * F(M, b) * (Z - F(M, b)) for b in fam), F(0)) / M
                qs = sum((y * y * (Z - y) for y in ys), F(0))
                chk('C1 gcd mass <= sum s y (Z-y)/M <= sum q/M', mBB + mBV <= mid <= qs / M, (n, M, V, fam),
                    ratio=(mBB + mBV) / (qs / M) if qs else 0)
                Ft = lambda t: q(Y) ** 2 / t ** 2 + 5 * q(Y) / t + 6 + q(Y) * t * (q(Z) - t) / Mf
                if r:
                    chk('C3 Z >= 3 tau', Z >= 3 * tau, (n, M, V))
                    t1 = q(tau); qm = m0 * m0 * (q(Z) - m0); qt = t1 * t1 * (q(Z) - t1); sl = (qt - qm) / (t1 - m0); Ic = qm - sl * m0
                    chk('C3 chord sum q <= r I + sl Y', q(qs) <= (r * Ic + sl * q(Y)) * (1 + EPS) + EPS, (n, M, V, fam))
                    lhs = (r + 3) * (r + 2) + q(qs) / Mf
                    chk('C3 (r+3)(r+2) + sum q/M <= max_t F_t', lhs <= max(Ft(t1), Ft(m0)) * (1 + EPS), (n, M, V, fam),
                        ratio=lhs / max(Ft(t1), Ft(m0)))
                cls = list(fam) + list(V)
                for x in wins:
                    Ls = [cnt(b, x, M) for b in fam]; Lam = sum(Ls); LV = sum(cnt(v, x, M) for v in V); Ls_ = Lam + LV
                    pc = sum(cnt(lcm(a, b), x, M) for a in cls for b in cls if a != b)
                    chk('C2 pair counts <= (r+3)(r+2) + gcd mass + VV', pc <= (r + 3) * (r + 2) + mBB + mBV + mVV, (n, M, V, fam, x))
                    chk('C4 Lambda < Lambda* + 3 - y_V', Lam < Ls_ + 3 - yV, (n, M, V, x))
                    if r: chk('C4 Y < (1+eta) Lambda', q(Y) < A * Lam * (1 + EPS), (n, M, fam, x))
                    if 100 * M >= 64 * n * n:
                        UV = union_count(list(V), x, M); k = UV + 1; B = q(Ls_ + 3)
                        def g(t, y, extra):
                            Yb = A * (B - y); return Yb ** 2 / t ** 2 + 5 * Yb / t + 6 + Yb * t * (Yb + 2 * y - t) / Mf + extra
                        gm = max(g(q(tau), q(ym), F(4, 5) * q(ym)), g(m0, q(ym), q(F(4, 3) * (k + 5))))
                        chk('C4 sum d^2 < Lambda* + max g', Ls_ + pc < (Ls_ + gm) * (1 + EPS), (n, M, V, fam, x), ratio=(Ls_ + pc) / (Ls_ + gm))
                # Case 2
                if not r: continue
                dlt = {}
                for b in fam:
                    ds = [v // math.gcd(v, b) for v in V]
                    chk('D1 d_iv >= 2', min(ds) >= 2, (n, M, V, b))
                    dlt[b] = avoid_density(ds)
                    chk('D1 delta_i >= 4/15', dlt[b] >= F(4, 15), (n, M, V, b, ds))
                Gp = lambda b1, b2: F(M * math.gcd(b1, b2), b1 * b2)
                for lam in (F(0), F(1, 2), F(1)):
                    dl = lam + (1 - lam) * F(4, 15); rho = lam / dl; Zr = Y + 2 * rho * yV
                    E = 4 * lam + 8 * (1 - lam); U = lam + 8 * (1 - lam)
                    a = {b: lam + (1 - lam) * dlt[b] for b in fam}
                    lhs = sum((min(a[fam[i]], a[fam[j]]) * Gp(fam[i], fam[j]) for i in range(r) for j in range(i + 1, r)), F(0))
                    lhs += lam * sum((Gp(b, v) for b in fam for v in V), F(0))
                    rhs = sum((a[b] * big[b] * F(M, b) * (Zr - F(M, b)) for b in fam), F(0)) / (2 * M)
                    chk('D4 per-class WZ', lhs <= rhs, (n, M, V, fam, lam), ratio=lhs / rhs if rhs else 0)
                    for x in wins[:3]:
                        Sp = {}
                        for b in fam:
                            S = set(range((x // b + 1) * b, x + M + 1, b)); Sp[b] = {t for t in S if all(t % v for v in V)}
                            spare = len(Sp[b]) - len(cof[b])     # demand of class b = its GS elements (Lemma T)
                            bnd = a[b] * big[b] - lam * sum(Gp(b, v) for v in V) - E
                            chk('D2 hybrid spare', spare >= bnd, (n, M, V, b, x, lam))
                        for i in range(r):
                            for j in range(i + 1, r):
                                b1, b2 = fam[i], fam[j]
                                chk('D3 overlap <= min a G + U', len(Sp[b1] & Sp[b2]) <= min(a[b1], a[b2]) * Gp(b1, b2) + U, (n, M, V, b1, b2, x, lam))
print('g_band: n=%s, %d values of M per n in [%s n^2, %s n^2): %d (n, M) points' % (sys.argv[1], nM, CLO, CHI, npts))
for k in sorted(tests):
    print('  %-48s tests %8d  fails %d%s' % (k, tests[k], fails.get(k, 0), ('  max ratio %.4f' % worst[k]) if k in worst else ''))
print('TOTAL tests %d, failures %d' % (sum(tests.values()), sum(fails.values())))
