# Guards for Lemma C1C and Lemma C2P (notes/xv6-lower-claude-2026-12-04.md) on real GS(M; 2n-2) data.
# Exact integers/Fractions for window counts, gcd masses and the polynomial bounds; quantities with roots (eta, omega',
# M^(1/3)) via mpmath at 50 digits with relative slack 1e-30.  Imports the lab's gscore.py read-only.
# Configurations: small values v of GS(M; 2n-2) with v^2 > M (the XV setting), families of big classes beta (full set,
# 5 random subsets, empty), 5 windows (offsets 0, -1, -M/2, two random).
# Tests (all are proved inequalities; a failure would refute a step of the note):
#  F1  M^(1/3) <= y_i <= tau, s_i <= y_i, s_i^2 >= beta_i, gcd(beta_i, v) <= s_i;  y_v > tau, y_v >= y_m
#  F2  sum over ordered pairs (big-big, big-v both orders) of G_ab <= sum_i s_i y_i (Z - y_i)/M <= sum_i q(y_i)/M,
#      Z = Y + 2 y_v, q(y) = y^2 (Z - y)
#  F3  sum_{a != b} |S_a ∩ S_b| (window counts) <= r(r+1) + sum G_ab
#  F4  (only if Z >= 3 tau) q convex on [m0, tau]: sum q(y_i) <= r I + sl Y (chord), and
#      r^2 + r + sum q/M <= max(F_tau, F_m0),  F_t = Y^2/t^2 + Y/t + Y t (Z - t)/M
#  F5  Lambda < Lambda* + 1 - y_v,  Y < (1 + eta) Lambda,  Y > Lambda - r,  r < omega' Lambda
#  F6  max_t F_t(Y, Y + 2y_v) <= max_t g_t(y_m),  g_t(y) = F_t(A(B - y), A(B - y) + 2y),  B = Lambda* + 1
#  F7  (only if Z >= 3 tau) sum_x d(x)^2 = Lambda* + sum |S_a ∩ S_b| < Lambda* + max_t g_t(y_m)   [whole Case 1 bound]
#  F8  per-class Lemma WZ: sum_{i<j} min(a_i,a_j) G_ij + lam sum_i G_iv <= sum_i a_i s_i y_i (Z_rho - y_i)/(2M),
#      lam in {0, 1/2, 1}, a_i = lam + (1-lam) delta_i, delta_i = 1 - 1/d_i, d_i = v/gcd(v, beta_i), rho = lam/delta_lam
#  F9  Jensen: sum_i sqrt(M/y_i)(1 - theta_i) >= r phi(Y/r), theta_i = y_i (Z_rho - y_i)/(2M), phi(y) = sqrt(M/y)(1 - y(Z_rho - y)/(2M))
#      and sum_i a_i s_i (1 - theta_i) >= delta_lam r phi(Y/r)   (when all theta_i <= 1)
# usage: g6.py n1,n2,.. nM CLO CHI
import sys, random, math
from fractions import Fraction as F
from mpmath import mp, mpf, cbrt, sqrt
mp.dps = 50
sys.dont_write_bytecode = True
sys.path.insert(0, '/path/to/erdos-708/src/hall_dec3')
from gscore import gs_list
random.seed(20261204)
ns = [int(x) for x in sys.argv[1].split(',')]; nM = int(sys.argv[2]); CLO = F(sys.argv[3]); CHI = F(sys.argv[4])
EPS = mpf(10) ** -30
tests = {}; fails = {}; worst = {}; npts = 0; zbig = 0; zsmall = 0
def chk(nm, ok, info=None, ratio=None):
    tests[nm] = tests.get(nm, 0) + 1
    if ratio is not None:
        worst[nm] = max(worst.get(nm, float(ratio)), float(ratio))
    if not ok:
        fails[nm] = fails.get(nm, 0) + 1
        if fails[nm] <= 3: print('FAIL', nm, info, flush=True)
def cnt(p, x, M): return (x + M) // p - x // p
def q(x): return mpf(x.numerator) / x.denominator if isinstance(x, F) else mpf(x)
for n in ns:
    lo, hi = math.ceil(CLO * n * n), math.ceil(CHI * n * n) - 1
    Ms = sorted(set(lo + ((hi - lo) * j) // max(1, nM - 1) for j in range(nM)))
    for M in Ms:
        npts += 1
        G = gs_list(M, 2 * n - 2); tau = F(M, 2 * n)
        small = set(); big = {}
        for a in G:
            b = next(d for d in range(1, a + 1) if a % d == 0 and d > tau); c = a // b
            if b < 2 * n:
                small.add(b)
                if c > tau: small.add(c)
            else:
                p = next(p for p in range(2, b + 1) if b % p == 0); big[b] = b // p
        vs = [v for v in sorted(small) if v * v > M]
        if len(vs) > 12: vs = random.sample(vs, 12)
        bigs = sorted(big)
        Mf = mpf(M); sig = sqrt(Mf / n); m0 = cbrt(Mf); X = 1 / m0
        eta = min(1 / sig, X / (1 - X)); om = min(cbrt((1 + 1 / sig) / Mf), 1 / (m0 - 1)); A = 1 + eta
        ym = F(M, 2 * n - 1); d = ym - 1
        for b in bigs:
            y = F(M, b); s = big[b]
            chk('F1 M^(1/3) <= y_i <= tau', q(y) >= m0 * (1 - EPS) and y <= tau, (n, M, b))
            chk('F1 s_i <= y_i, s_i^2 >= beta_i', s <= y and s * s >= b, (n, M, b))
        fams = []
        if bigs:
            fams.append(list(bigs))
            for _ in range(5): fams.append(random.sample(bigs, random.randint(1, len(bigs))))
        fams.append([])
        wins = [0, -1, -(M // 2), random.randrange(10 ** 9), random.randrange(10 ** 12)]
        for v in vs:
            yv = F(M, v)
            chk('F1 y_v > tau, y_v >= y_m', yv > tau and yv >= ym, (n, M, v))
            for b in bigs:
                chk('F1 gcd(beta, v) <= s', math.gcd(b, v) <= big[b], (n, M, b, v))
            for fam in fams:
                r = len(fam); ys = [F(M, b) for b in fam]; Y = sum(ys, F(0)); Z = Y + 2 * yv
                # gcd masses
                mBB = sum((F(M * math.gcd(a, b), a * b) for a in fam for b in fam if a != b), F(0))
                mBV = 2 * sum((F(M * math.gcd(b, v), b * v) for b in fam), F(0))
                mid = sum((F(big[b]) * F(M, b) * (Z - F(M, b)) for b in fam), F(0)) / M
                qs = sum((y * y * (Z - y) for y in ys), F(0))
                chk('F2 gcd mass <= sum s y (Z-y)/M <= sum q/M', mBB + mBV <= mid <= qs / M, (n, M, v, fam),
                    ratio=(mBB + mBV) / (qs / M) if qs else 0)
                if Z >= 3 * tau and r:
                    zbig += 1
                    t1 = q(tau); mm = m0
                    qm = mm * mm * (q(Z) - mm); qt = t1 * t1 * (q(Z) - t1)
                    sl = (qt - qm) / (t1 - mm); Ic = qm - sl * mm
                    chk('F4 chord: sum q <= r I + sl Y', q(qs) <= (r * Ic + sl * q(Y)) * (1 + EPS) + EPS, (n, M, v, fam),
                        ratio=q(qs) / (r * Ic + sl * q(Y)))
                    Ft = lambda t: q(Y) ** 2 / t ** 2 + q(Y) / t + q(Y) * t * (q(Z) - t) / Mf
                    lhs = r * r + r + q(qs) / Mf
                    chk('F4 r^2 + r + sum q/M <= max(F_tau, F_m0)', lhs <= max(Ft(t1), Ft(mm)) * (1 + EPS), (n, M, v, fam),
                        ratio=lhs / max(Ft(t1), Ft(mm)))
                elif r:
                    zsmall += 1
                for x in wins:
                    Ls = [cnt(b, x, M) for b in fam]; Lam = sum(Ls); Lv = cnt(v, x, M); Ls_ = Lam + Lv
                    cls = list(fam) + [v]
                    pc = sum(cnt(a * b // math.gcd(a, b), x, M) for a in cls for b in cls if a != b)
                    chk('F3 pair counts <= r(r+1) + sum G', pc <= r * (r + 1) + mBB + mBV, (n, M, v, fam, x),
                        ratio=pc / (r * (r + 1) + mBB + mBV) if (r * (r + 1) + mBB + mBV) else 0)
                    chk('F5 Lambda < Lambda* + 1 - y_v', Lam < Ls_ + 1 - yv, (n, M, v, x))
                    if r:
                        chk('F5 Y < (1+eta) Lambda, Y > Lambda - r', q(Y) < A * Lam * (1 + EPS) and Y > Lam - r, (n, M, fam, x),
                            ratio=q(Y) / (A * Lam))
                        chk('F5 r < omega\' Lambda', r < om * Lam * (1 + EPS), (n, M, fam, x), ratio=r / (om * Lam))
                    # F6, F7
                    Dm = q(Ls_ - d); Yb = A * Dm
                    gt = lambda t: Yb ** 2 / t ** 2 + Yb / t + Yb * t * (Yb + 2 * q(ym) - t) / Mf
                    gmax = max(gt(q(tau)), gt(m0))
                    if r:
                        Ft = lambda t: q(Y) ** 2 / t ** 2 + q(Y) / t + q(Y) * t * (q(Z) - t) / Mf
                        fm = max(Ft(q(tau)), Ft(m0))
                        chk('F6 max_t F_t(Y) <= max_t g_t(y_m)', fm <= gmax * (1 + EPS), (n, M, v, fam, x), ratio=fm / gmax)
                    if Z >= 3 * tau:
                        sd2 = Ls_ + pc
                        chk('F7 sum d^2 < Lambda* + max_t g_t(y_m)', sd2 < (Ls_ + gmax) * (1 + EPS), (n, M, v, fam, x),
                            ratio=sd2 / (Ls_ + gmax))
                # Case 2 (per class)
                if r:
                    dlt = {b: 1 - F(1, v // math.gcd(v, b)) for b in fam}
                    for lam in (F(0), F(1, 2), F(1)):
                        dlam = lam + (1 - lam) * F(1, 2); rho = lam / dlam; Zr = Y + 2 * rho * yv
                        a = {b: lam + (1 - lam) * dlt[b] for b in fam}
                        Gp = lambda b1, b2: F(M * math.gcd(b1, b2), b1 * b2)
                        lhs = sum((min(a[fam[i]], a[fam[j]]) * Gp(fam[i], fam[j]) for i in range(r) for j in range(i + 1, r)), F(0))
                        lhs += lam * sum((Gp(b, v) for b in fam), F(0))
                        rhs = sum((a[b] * big[b] * F(M, b) * (Zr - F(M, b)) for b in fam), F(0)) / (2 * M)
                        chk('F8 per-class WZ', lhs <= rhs, (n, M, v, fam, lam), ratio=lhs / rhs if rhs else 0)
                        ths = {b: F(M, b) * (Zr - F(M, b)) / (2 * M) for b in fam}
                        yb = Y / r
                        phi = sqrt(Mf / q(yb)) * (1 - q(yb) * (q(Zr) - q(yb)) / (2 * Mf))
                        sj = sum(sqrt(Mf / q(F(M, b))) * (1 - q(ths[b])) for b in fam)
                        chk('F9 Jensen sum phi(y_i) >= r phi(Y/r)', sj >= r * phi * (1 - EPS) - EPS, (n, M, v, fam, lam),
                            ratio=r * phi / sj if sj > 0 else 0)
                        if all(t <= 1 for t in ths.values()):
                            sa = sum(q(a[b] * big[b] * (1 - ths[b])) for b in fam)
                            chk('F9 sum a s (1-theta) >= dl r phi(Y/r)', sa >= q(dlam) * r * phi * (1 - EPS) - EPS, (n, M, v, fam, lam),
                                ratio=q(dlam) * r * phi / sa if sa > 0 else 0)
print('points (n, M):', npts, '| families with r >= 1: Z >= 3 tau:', zbig, ', Z < 3 tau:', zsmall)
print('tests:', dict(sorted(tests.items())))
print('total tests:', sum(tests.values()))
print('failures:', fails if fails else 0)
print('max ratios:', {k: round(v, 4) for k, v in sorted(worst.items())})
