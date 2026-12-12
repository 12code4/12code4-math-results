# lower060 guards (note: notes/lower060-claude-2026-12-04.md).  Exact integers / Fractions; M^(1/3), eta via mpmath
# (50 digits, relative slack 1e-30).  Imports the lab's gscore.py read-only.
# Part S (shapes, all antichain triples v1 < v2 < v3 <= NS, exact integers):
#   S1  Lemma VVs:  sum_{i != j} 1/lcm(v_i, v_j) <= Rh(sigma) sum 1/v,  sigma = v3 sum 1/v  (= y_V / y_min)
#   S2  Lemma VV3:  sum_{i<j} 1/lcm(v_i, v_j) - 1/lcm(v1, v2, v3) <= (9/31) sum 1/v
# Part R (real GS(M; 2n-2), antichain triples V of small values (tau, 2n) (<= 15 per M), big-class families, 5 windows):
#   R1  VVs at M:  sum_ordered M/lcm <= Rh(y_V/y_o) y_V,  y_o = M/(2n-1)
#   R2  VV3 window form: |U_V ∩ I| > (22/31) y_V - 7;  cap: y_V < (31/22)(k + 6), k = |U_V ∩ I| + 1
#   R3  D3Y Case 1 (per configuration, y = y_V not reduced):  sum d^2 = Lambda* + pair counts
#         < Lambda* + max( F_tau(Yb, Yb + 2y) + Rh(y/y_o) y ,  F_m0(Yb, Yb + 2y) + min(Rh(y/y_o) y, (10/11)(k + 6)) ),
#       F_t(Y, Z) = Y^2/t^2 + 5Y/t + 6 + Y t (Z - t)/M,  Yb = A (Lambda* + 3 - y),  A = 1 + eta
#   X1  X6C Case 1 (V empty, r >= 1 big classes, Y >= 3 tau):  pair counts <= r(r-1) + gcd mass  and
#       r(r-1) + sum q/M <= max_{t in {tau, m0}} (Y^2/t^2 - Y/t + Y t (Y - t)/M),  q(y) = y^2 (Y - y)
# usage: g_lower060.py NS n1,n2,.. nM CLO CHI seed
import sys, random, math, itertools, time
from fractions import Fraction as F
from mpmath import mp, mpf, cbrt, sqrt
mp.dps = 50
sys.dont_write_bytecode = True
sys.path.insert(0, '/path/to/erdos-708/src/hall_dec3')
from gscore import gs_list
NS = int(sys.argv[1]); ns = [int(x) for x in sys.argv[2].split(',')]; nM = int(sys.argv[3])
CLO = F(sys.argv[4]); CHI = F(sys.argv[5]); random.seed(int(sys.argv[6]))
EPS = mpf(10) ** -30; t0 = time.time()
tests = {}; fails = {}; worst = {}
def chk(nm, ok, info=None, ratio=None):
    tests[nm] = tests.get(nm, 0) + 1
    if ratio is not None: worst[nm] = max(worst.get(nm, float(ratio)), float(ratio))
    if not ok:
        fails[nm] = fails.get(nm, 0) + 1
        if fails[nm] <= 3: print('FAIL', nm, info, flush=True)
STEPS = [(F(29, 8), F(11, 25)), (F(19, 4), F(16, 29)), (F(31, 6), F(12, 19))]
def Rh(s):
    for lim, r in STEPS:
        if s < lim: return r
    return F(20, 31)
def lcm(a, b): return a // math.gcd(a, b) * b
# ---------------- Part S
STEPI = [(29, 8, 11, 25), (19, 4, 16, 29), (31, 6, 12, 19)]
s1 = s2 = 0; w1 = w2 = 0.0; a1 = a2 = None
for v3 in range(3, NS + 1):
    for v2 in range(2, v3):
        if v3 % v2 == 0: continue
        l23 = lcm(v2, v3)
        for v1 in range(1, v2):
            if v2 % v1 == 0 or v3 % v1 == 0: continue
            L = lcm(v1, l23); Sv = L // v1 + L // v2 + L // v3                # L * sum 1/v
            Sp = L // lcm(v1, v2) + L // lcm(v1, v3) + L // l23              # L * sum_{unordered} 1/lcm
            ra, rb = 20, 31                                                   # Rh(sigma), sigma = v3 Sv / L (exact)
            for p_, q_, a_, b_ in STEPI:
                if q_ * v3 * Sv < p_ * L: ra, rb = a_, b_; break
            s1 += 1; s2 += 1
            if not (rb * 2 * Sp <= ra * Sv): chk('S1 VVs shape', False, (v1, v2, v3))
            if not (31 * (Sp - 1) <= 9 * Sv): chk('S2 VV3 shape', False, (v1, v2, v3))
            r1 = 2 * Sp * rb / (ra * Sv); r2 = 31 * (Sp - 1) / (9 * Sv)
            if r1 > w1: w1, a1 = r1, (v1, v2, v3)
            if r2 > w2: w2, a2 = r2, (v1, v2, v3)
tests['S1 VVs shape'] = s1; tests['S2 VV3 shape'] = s2; worst['S1 VVs shape'] = w1; worst['S2 VV3 shape'] = w2
print('Part S: %d antichain triples with v3 <= %d; max ratio S1 %.9f at %s, S2 %.9f at %s; %.0f s'
      % (s1, NS, w1, a1, w2, a2, time.time() - t0), flush=True)
# ---------------- Part R
def cnt(p, x, M): return (x + M) // p - x // p
def q(x): return mpf(x.numerator) / x.denominator if isinstance(x, F) else mpf(x)
def union_count(mods, x, M):
    tot = 0
    for k in range(1, len(mods) + 1):
        for S in itertools.combinations(mods, k):
            l = 1
            for m in S: l = lcm(l, m)
            tot += (-1) ** (k + 1) * cnt(l, x, M)
    return tot
npts = 0
for n in ns:
    lo, hi = math.ceil(CLO * n * n), math.ceil(CHI * n * n) - 1
    Ms = sorted(set(lo + ((hi - lo) * j) // max(1, nM - 1) for j in range(nM)))
    for M in Ms:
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
        trip = [t for t in itertools.combinations(sm, 3) if all(t[j] % t[i] for i in range(3) for j in range(i + 1, 3))]
        if len(trip) > 15: trip = random.sample(trip, 15)
        bigs = sorted(big)
        Mf = mpf(M); kmx = n + 1; sig = sqrt(Mf / kmx); m0 = cbrt(Mf); X = 1 / m0
        eta = min(1 / sig, X / (1 - X)); A = 1 + eta
        fams = [list(bigs)] + [random.sample(bigs, random.randint(1, len(bigs))) for _ in range(4)] if bigs else [[]]
        wins = [0, -1, -(M // 2), random.randrange(10 ** 9), random.randrange(10 ** 12)]
        Ft = lambda t, Y, Z: Y ** 2 / t ** 2 + 5 * Y / t + 6 + Y * t * (Z - t) / Mf
        for V in trip:
            yV = sum(F(M, v) for v in V); pairs = [(V[i], V[j]) for i in range(3) for j in range(i + 1, 3)]
            mVV = 2 * sum((F(M, lcm(v, w)) for v, w in pairs), F(0)); R = Rh(yV / yo)
            chk('R1 VVs at M: sum_ordered M/lcm <= Rh(y_V/y_o) y_V', mVV <= R * yV, (n, M, V), ratio=mVV / (R * yV))
            for x in wins:
                UV = union_count(list(V), x, M)
                chk('R2 |U_V ∩ I| > (22/31) y_V - 7', UV > F(22, 31) * yV - 7, (n, M, V, x))
                chk('R2 cap y_V < (31/22)(k + 6)', yV < F(31, 22) * (UV + 1 + 6), (n, M, V, x), ratio=yV / (F(31, 22) * (UV + 7)))
            for fam in fams:
                cls = list(fam) + list(V)
                for x in wins:
                    Lam = sum(cnt(b, x, M) for b in fam); LV = sum(cnt(v, x, M) for v in V); Ls = Lam + LV
                    pc = sum(cnt(lcm(a, b), x, M) for a in cls for b in cls if a != b)
                    UV = union_count(list(V), x, M); k = UV + 1
                    Yb = A * (q(Ls + 3) - q(yV)); Zb = Yb + 2 * q(yV)
                    gt = Ft(q(tau), Yb, Zb) + q(R * yV); gm = Ft(m0, Yb, Zb) + q(min(R * yV, F(10, 11) * (k + 6)))
                    bound = Ls + max(gt, gm)
                    chk('R3 D3Y Case 1: sum d^2 < Lambda* + max(tau-, m0-branch)', Ls + pc < bound * (1 + EPS), (n, M, V, fam, x),
                        ratio=(Ls + pc) / bound)
        # X1: V empty
        for fam in fams:
            r = len(fam)
            if not r: continue
            ys = [F(M, b) for b in fam]; Y = sum(ys, F(0))
            mBB = sum((F(M * math.gcd(a, b), a * b) for a in fam for b in fam if a != b), F(0))
            qs = sum((y * y * (Y - y) for y in ys), F(0))
            for x in wins:
                pc = sum(cnt(lcm(a, b), x, M) for a in fam for b in fam if a != b)
                chk('X1 pair counts <= r(r-1) + gcd mass (V empty)', pc <= r * (r - 1) + mBB, (n, M, r, x))
            if Y >= 3 * tau:
                F0 = lambda t: q(Y) ** 2 / t ** 2 - q(Y) / t + q(Y) * t * (q(Y) - t) / Mf
                lhs = r * (r - 1) + q(qs) / Mf; rhs = max(F0(q(tau)), F0(m0))
                chk('X1 chord r(r-1) + sum q/M <= max_t F0_t (Y >= 3 tau)', lhs <= rhs * (1 + EPS), (n, M, r), ratio=lhs / rhs)
print('Part R: %d values of M over n in %s, %s n^2 <= M < %s n^2' % (npts, ns, CLO, CHI))
for nm in sorted(tests):
    print('  %-62s %8d checks, %d failures%s' % (nm, tests[nm], fails.get(nm, 0),
          ('' if nm not in worst else ', worst ratio %.6f' % worst[nm])))
print('ALL GUARDS PASS' if not fails else 'GUARD FAILURES: %s' % fails, '; %.0f s' % (time.time() - t0))
