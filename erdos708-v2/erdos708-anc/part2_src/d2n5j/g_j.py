# Guards for Lemma J (note.md section 3) on real GS(M; 2n-2) data.  Exact integers/Fractions for counts and gcd
# masses; the quantities with roots (eta, omega', nu) are computed with mpmath at 50 digits and compared with a
# relative slack of 1e-30 (reported ratios are floats).  Imports the lab's gscore.py read-only.
# Configurations: antichain pairs (v, w) of small values of GS(M; 2n-2) (v < w < 2n, v does not divide w), families of
# big classes beta (random subsets and the full set), 5 windows (offsets 0, -1, -M/2, two random).
# Tests (all are proved inequalities; a failure would refute a step of the note):
#  J1  sum_{ordered, not V-V} G_ab + 2M/lcm(v,w) <= H(Y, y_V)/(2n),  H = Y(Y + 2y_V - tau) + (4/5) n y_V   [Lemma G + VV]
#  J2  sum_{ordered a != b} |S_a ∩ S_b| (window counts) < (r+1)(r+2) + H(Y, y_V)/(2n)
#  J3  Lambda < Lambda* - y_V + 2  and  Y < (1+eta) Lambda
#  J4  r <= Y M^(-1/3), r < omega' Lambda, hence r < nu (Lambda* + 2 - y_V)
#  J5  (r+1)(r+2) + H(Y,y_V)/(2n) <= (nu D+1)(nu D+2) + h(y_m)/(2n), D = Lambda* - y_m + 2, h(y) = A D(y)(A D(y) + 2y - tau) + (4/5) n y
#  J6  sum_x d(x)^2 < Q(Lambda*) = Lambda* + (nu D+1)(nu D+2) + h(y_m)/(2n)      (the whole Case 1 bound, k-free form)
#  J7  |U_V| > (4/5) y_V - 3                                                     (k_lo)
#  J8  y_V >= y_m = 2M/(2n-1) and 2 y_m - tau >= (4/5) n  (only for M >= (8/15) n^2)
# usage: g_j.py n1,n2,.. nM CLO CHI
import sys, os, random, math
from fractions import Fraction as F
from mpmath import mp, mpf, cbrt, sqrt
mp.dps = 50
sys.dont_write_bytecode = True
sys.path.insert(0, '/path/to/erdos-708/src/hall_dec3')
from gscore import gs_list
random.seed(2026)
ns = [int(x) for x in sys.argv[1].split(',')]; nM = int(sys.argv[2]); CLO = F(sys.argv[3]); CHI = F(sys.argv[4])
def cnt(p, x, M): return (x + M) // p - x // p
def mults(p, x, M): return range((x // p + 1) * p, x + M + 1, p)
tests = {}; fail = {}; worst = {}; npts = 0
EPS = mpf(10) ** -30
def chk(nm, ok, info=None, ratio=None):
    tests[nm] = tests.get(nm, 0) + 1
    if ratio is not None: worst[nm] = max(worst.get(nm, ratio), ratio)
    if not ok:
        fail[nm] = fail.get(nm, 0) + 1
        if fail[nm] <= 3: print('FAIL', nm, info, flush=True)
def mpq(x): return mpf(x.numerator) / x.denominator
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
                q = next(p for p in range(2, b + 1) if b % p == 0); big[b] = b // q
        small = sorted(small); bigs = sorted(big)
        ac2 = [(v, w) for i, v in enumerate(small) for w in small[i + 1:] if w % v]
        if len(ac2) > 25: ac2 = random.sample(ac2, 25)
        kmax = n + 3; Mf = mpf(M)
        sig = sqrt(Mf / kmax); X = 1 / cbrt(Mf); eta = min(1 / sig, X / (1 - X))
        om = min(cbrt((1 + 1 / sig) / Mf), 1 / (cbrt(Mf) - 1)); A = 1 + eta; nu = min(om, A * X)
        ym = F(2 * M, 2 * n - 1); d = ym - 2
        if 15 * M >= 8 * n * n: chk('J8 2y_m - tau >= (4/5) n', 2 * ym - tau >= F(4, 5) * n, (n, M))
        wins = [0, -1, -(M // 2), random.randrange(10 ** 9), random.randrange(10 ** 12)]
        fams = []
        if bigs:
            fams.append(list(bigs))
            for _ in range(5): fams.append(random.sample(bigs, random.randint(1, len(bigs))))
        fams.append([])                                   # r = 0 is allowed by the bound too
        for x in wins:
            for (v, w) in ac2:
                yV = F(M, v) + F(M, w); lvw = v * w // math.gcd(v, w)
                Sv = set(mults(v, x, M)); Sw = set(mults(w, x, M)); UV = len(Sv | Sw)
                chk('J7 |U_V| > (4/5) y_V - 3', UV > F(4, 5) * yV - 3, (n, M, v, w, x))
                chk('J8 y_V >= y_m', yV >= ym, (n, M, v, w))
                for fam in fams:
                    r = len(fam); Y = sum((F(M, b) for b in fam), F(0))
                    Ls = [cnt(b, x, M) for b in fam]; Lam = sum(Ls); Lstar = Lam + len(Sv) + len(Sw)
                    # gcd masses
                    massBB = sum((F(M * math.gcd(bi, bj), bi * bj) for bi in fam for bj in fam if bi != bj), F(0))
                    massBV = 2 * sum((F(M * math.gcd(b, u), b * u) for b in fam for u in (v, w)), F(0))
                    massVV = 2 * F(M, lvw)
                    H = Y * (Y + 2 * yV - tau) + F(4, 5) * n * yV
                    tot = massBB + massBV + massVV
                    chk('J1 gcd mass (Lemma G + VV/5) <= H/(2n)', tot <= H / (2 * n), (n, M, v, w, fam), ratio=float(tot / (H / (2 * n))))
                    # actual pair counts
                    cls = [('b', b) for b in fam] + [('v', v), ('v', w)]
                    pc = 0
                    for i in range(len(cls)):
                        for j in range(len(cls)):
                            if i != j:
                                a1, a2 = cls[i][1], cls[j][1]; pc += cnt(a1 * a2 // math.gcd(a1, a2), x, M)
                    rhs2 = (r + 1) * (r + 2) + H / (2 * n)
                    chk('J2 sum |S_a ∩ S_b| < (r+1)(r+2) + H/(2n)', pc < rhs2, (n, M, v, w, fam, x), ratio=float(pc / rhs2))
                    chk('J3 Lambda < Lambda* - y_V + 2', Lam < Lstar - yV + 2, (n, M, v, w, x))
                    if r:
                        chk('J3 Y < (1+eta) Lambda', mpq(Y) < A * Lam * (1 + EPS), (n, M, fam, x), ratio=float(mpq(Y) / (A * Lam)))
                        chk('J4 r <= Y M^(-1/3)', r <= mpq(Y) * X * (1 + EPS), (n, M, fam), ratio=float(r / (mpq(Y) * X)))
                        chk('J4 r < omega\' Lambda', r < om * Lam * (1 + EPS), (n, M, fam, x), ratio=float(r / (om * Lam)))
                        chk('J4 r < nu (Lambda* + 2 - y_V)', r < nu * mpq(Lstar + 2 - yV) * (1 + EPS), (n, M, fam, x), ratio=float(r / (nu * mpq(Lstar + 2 - yV))))
                    Dm = mpq(Lstar - d)
                    hym = A * Dm * (A * Dm + mpq(2 * ym - tau)) + mpf(4) / 5 * n * mpq(ym)
                    Qm = (nu * Dm + 1) * (nu * Dm + 2) + hym / (2 * n)
                    lhs5 = mpq(rhs2)
                    if 15 * M >= 8 * n * n:
                        chk('J5 (r+1)(r+2) + H/(2n) <= value at y_m', lhs5 <= Qm * (1 + EPS), (n, M, v, w, fam, x), ratio=float(lhs5 / Qm))
                        sd2 = Lstar + pc
                        chk('J6 sum d^2 < Q(Lambda*)', sd2 < (Lstar + Qm) * (1 + EPS), (n, M, v, w, fam, x), ratio=float(sd2 / (Lstar + Qm)))
print('points (n, M):', npts)
print('tests:', dict(sorted(tests.items())))
print('total tests:', sum(tests.values()))
print('failures:', fail if fail else 0)
print('max ratios:', {k: round(v, 4) for k, v in sorted(worst.items())})
