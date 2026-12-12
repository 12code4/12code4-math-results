# hall17 guards on real GS(M; 2n-2) data, exact integers/Fractions. Tests the NEW steps:
#  R' : y >= M^(1/3) (M^2 >= beta^3), s <= y;  families: r^3 M <= Y^3, Y < Lambda + r, (Lambda/r + 1)^3 > M
#  G  : gcd mass over non-V-V ordered pairs <= tau Y (Y + 2 yV - tau)/M ; yV >= yVmin ; the Case-1 pair count
#       Sum_{a != b, not VV} |S_a ∩ S_b| <= #pairs + tau Y (Y + 2yV - tau)/M ; b1-condition yVmin*k/kmax >= tau/2 analogue
#  L  : lam-mixed pair bound |S_i' ∩ S_j'| <= lam (G+1) + (1-lam)(delta_ij G + u) and its sum with W'' weights a_i
#  H  : arithmetic chain sqrt(Y)((U/2) sqrt r + b/sqrt r) <= max((e+1) sqrt Y, (U/2) Y M^-1/6 + b M^1/6) (squared, exact)
# usage: g17.py n1,n2,.. nM CLO CHI
import sys, random, math
from fractions import Fraction as F
import os; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')); sys.dont_write_bytecode = True
from gscore import gs_list
random.seed(17)
ns = [int(x) for x in sys.argv[1].split(',')]; nM = int(sys.argv[2]); CLO = F(sys.argv[3]); CHI = F(sys.argv[4])
def cnt(p, x, M): return (x + M) // p - x // p
def avoid_iv(a, b, ms): return sum(1 for t in range(a, b + 1) if all(t % d for d in ms))
def dens(ms):
    if any(d == 1 for d in ms): return F(0)
    tot = F(0); k = len(ms)
    for mask in range(1, 1 << k):
        l = 1; bits = 0
        for i in range(k):
            if mask >> i & 1: l = l * ms[i] // math.gcd(l, ms[i]); bits += 1
        tot += F((-1) ** (bits + 1), l)
    return 1 - tot
tests = {}; fail = {}; worst = {}
def chk(nm, c, info=None, ratio=None):
    tests[nm] = tests.get(nm, 0) + 1
    if ratio is not None: worst[nm] = max(worst.get(nm, ratio), ratio)
    if not c:
        fail[nm] = fail.get(nm, 0) + 1
        if fail[nm] <= 3: print("FAIL", nm, info, flush=True)
def cuberoot_le(a, b):  # a <= b^(1/3)  <=>  a^3 <= b  (a >= 0 rational)
    return a ** 3 <= b
def Hchk(Y, r, M, U, b, e):
    # check sqrt(Y)((U/2)sqrt r + b/sqrt r) <= max((e+1)sqrt Y, (U/2) Y M^(-1/6) + b M^(1/6)) numerically with margin
    import decimal
    decimal.getcontext().prec = 50
    Dd = decimal.Decimal
    Yd = Dd(Y.numerator) / Dd(Y.denominator); Md = Dd(M); rd = Dd(r); Ud = Dd(U.numerator) / Dd(U.denominator); bd = Dd(b.numerator) / Dd(b.denominator)
    m6 = Md ** (Dd(1) / Dd(6))
    lhs = Yd.sqrt() * (Ud / 2 * rd.sqrt() + bd / rd.sqrt())
    rhs = max((e + 1) * Yd.sqrt(), Ud / 2 * Yd / m6 + bd * m6)
    return lhs <= rhs * (1 + Dd(10) ** -30)
for n in ns:
    Ms = sorted(set(math.ceil(CLO * n * n) + ((math.ceil(CHI * n * n) - math.ceil(CLO * n * n)) * j) // nM for j in range(nM)))
    for M in Ms:
        G = gs_list(M, 2 * n - 2); tau = F(M, 2 * n)
        if not G: continue
        small = set(); big = {}
        for a in G:
            b = next(d for d in range(1, a + 1) if a % d == 0 and d > tau); c = a // b
            if b < 2 * n:
                small.add(b)
                if c > tau: small.add(c)
            else:
                q = next(p for p in range(2, b + 1) if b % p == 0); big[b] = b // q
        small = sorted(small); bigs = sorted(big)
        for b in bigs:
            s = big[b]; y = F(M, b)
            chk("R' y >= M^(1/3)", M * M >= b ** 3, (n, M, b))
            chk("R' s <= y and s^2 >= beta", s <= y and s * s >= b, (n, M, b))
        if not bigs: continue
        wins = [0, -1, -(M // 2), random.randrange(10 ** 9), random.randrange(10 ** 12)]
        # V configurations: singles, antichain pairs, antichain triples, chains (D2c)
        Vs = [(v,) for v in small]
        ac2 = [(v, w) for i, v in enumerate(small) for w in small[i + 1:] if w % v]
        ch2 = [(v, w) for i, v in enumerate(small) for w in small[i + 1:] if w % v == 0]
        ac3 = [(u, v, w) for i, u in enumerate(small) for j, v in enumerate(small[i + 1:], i + 1) for w in small[j + 1:] if v % u and w % u and w % v]
        for L_ in (Vs, ac2, ch2, ac3):
            if len(L_) > 25: L_[:] = random.sample(L_, 25)
        bb = bigs if len(bigs) <= 12 else random.sample(bigs, 12)
        for x in wins:
            # families of big classes
            for rep in range(4):
                fam = random.sample(bb, random.randint(1, len(bb)))
                r = len(fam); Y = sum(F(M, b) for b in fam); Lam = sum(cnt(b, x, M) for b in fam)
                chk("R' r^3 M <= Y^3", r ** 3 * M <= Y ** 3, (n, M, fam))
                chk("R' Y < Lambda + r", Y < Lam + r, (n, M, fam, x))
                chk("R' r (M^(1/3) - 1) < Lambda", (F(Lam, r) + 1) ** 3 > M, (n, M, fam, x))
                for V, kind in [(V, 'D1') for V in Vs] + [(V, 'D2n') for V in ac2] + [(V, 'D2c') for V in ch2] + [(V, 'D3') for V in ac3]:
                    Ve = V[:1] if kind == 'D2c' else V
                    yV = sum(F(M, v) for v in Ve)
                    q = len(Ve)
                    if kind in ('D2n', 'D3'): chk('G yV >= q M/(2n-1)', yV >= F(q * M, 2 * n - 1), (n, M, V))
                    cls = [('b', b) for b in fam] + [('v', v) for v in Ve]
                    mass = F(0); pc = 0; npairs = 0
                    for a_ in cls:
                        for b_ in cls:
                            if a_ == b_ or (a_[0] == 'v' and b_[0] == 'v'): continue
                            pa, pb = a_[1], b_[1]; g = math.gcd(pa, pb)
                            mass += F(M * g, pa * pb); pc += cnt(pa * pb // g, x, M); npairs += 1
                    bound = tau * Y * (Y + 2 * yV - tau) / M
                    chk('G gcd mass (non-VV, ordered) <= tau Y (Y+2yV-tau)/M', mass <= bound, (n, M, V, fam), ratio=float(mass / bound) if bound > 0 else 0)
                    chk('G pair count <= #pairs + tau Y(Y+2yV-tau)/M', pc <= npairs + bound, (n, M, V, fam, x))
                    # Case-2 lam-mixed pair bounds (D2n, D3, D1, D2c moduli)
                    if kind == 'D1' or rep > 1: continue
                    u = {'D2n': 4, 'D3': 8, 'D2c': 2}[kind]; e = {'D2n': 3, 'D3': 7, 'D2c': 1}[kind]
                    mods = {b: [v // math.gcd(v, b) for v in Ve] for b in fam}; dl = {b: dens(mods[b]) for b in fam}
                    Psi = tau * (Y - tau) if Y >= 2 * tau else Y * Y / 4; th = Psi / (2 * M)
                    for lam in (F(0), F(1, 2), F(1)):
                        tot = F(0); bd = F(0)
                        for i, bi in enumerate(fam):
                            for bj in fam[i + 1:]:
                                g = math.gcd(bi, bj); l = bi * bj // g; Gm = F(M * g, bi * bj)
                                u0 = x // l + 1; u1 = (x + M) // l
                                ov = avoid_iv(u0, u1, [v // math.gcd(v, l) for v in Ve])
                                dij = min(dl[bi], dl[bj])
                                pb = lam * (Gm + 1) + (1 - lam) * (dij * Gm + u)
                                chk('L pair overlap <= lam(G+1) + (1-lam)(delta_ij G + u)', ov <= pb, (n, M, V, bi, bj, x, lam))
                                tot += ov; bd += (lam + (1 - lam) * dij) * Gm
                        aw = sum((lam + (1 - lam) * dl[b]) * big[b] for b in fam)
                        chk("L W'' with weights lam + (1-lam) delta_i", bd <= th * aw, (n, M, V, fam, lam), ratio=float(bd / (th * aw)) if aw and th else 0)
                        U = lam + (1 - lam) * u
                        if r >= 1: chk('H chain at actual (r, Y)', Hchk(Y, r, M, U, e + 1 - U / 2, e), (n, M, r, Y))
print("tests:", dict(sorted(tests.items())))
print("total tests:", sum(tests.values()))
print("failures:", fail if fail else 0)
print("max ratios:", worst)
