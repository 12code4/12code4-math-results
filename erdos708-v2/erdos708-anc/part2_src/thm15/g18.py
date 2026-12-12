# hall18 guards on real GS(M; 2n-2) data, exact integers/Fractions (notes.md section 5). Imports gscore.py read-only:
# HALL_DEC3 env var (path of src/hall_dec3) or ../ relative to this file.  Tests the NEW steps:
#  HS : hybrid spare  |S_i'| - |C_i| >= a_i s_i - lam*sum_v G_iv - E  (and its two halves: Bonferroni spare
#       |S_i'| - |C_i| >= s_i - 1 - sum_v |S_i ∩ S(v)|, |S_i ∩ S(v)| < 1 + G_iv;  density spare > delta_i (s_i-1) - e)
#  WZ : weighted gcd lemma  sum_{i<j} min(a_i,a_j) G_ij + lam sum_i sum_v G_iv <= theta(Y + 2 rho y_V) sum_i a_i s_i
#  HO : hybrid overlap |S_i' ∩ S_j'| <= min(a_i,a_j) G_ij + U
#  X1 : X6 Case 1 gcd mass sum_{i != j} G_ij <= Y Psi(Y)/M
#  V1 : XV6 Case 1: (v^2 > M) y_v > tau and non-VV ordered gcd mass <= tau Y (Y + 2y_v - tau)/M <= tau W (W - tau)/M
#  DS : D-split D <= p l - p(p-1)/2 (elements of GS with both hard pieces in V)
#  Y54: y_V <= (5/4)(|U_V| + 3) for antichain pairs v, w of small values;  VV: |S(v) ∩ S(w)| < 1 + y_V/5 (D2n5)
#  CS : Lemma CS-bin  |union S(v_j)| > F(K, A, X) for K values <= X in one bin (x, x A/(A-1)]: real small values
#       and adversarial sets {g a_j}
#  PP : pair bound |S(v) ∪ S(w)| > 2M/w - 3 (v < w), hence pair-p and pair
# usage: g18.py n1,n2,.. nM CLO CHI
import sys, os, random, math
from fractions import Fraction as F
sys.dont_write_bytecode = True
sys.path.insert(0, os.environ.get('HALL_DEC3') or os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from gscore import gs_list
random.seed(18)
ns = [int(x) for x in sys.argv[1].split(',')]; nM = int(sys.argv[2]); CLO = F(sys.argv[3]); CHI = F(sys.argv[4])
def cnt(p, x, M): return (x + M) // p - x // p
def mults(p, x, M): return range((x // p + 1) * p, x + M + 1, p)
def dens(ms):
    if any(d == 1 for d in ms): return F(0)
    tot = F(0); k = len(ms)
    for mask in range(1, 1 << k):
        l = 1; bits = 0
        for i in range(k):
            if mask >> i & 1: l = l * ms[i] // math.gcd(l, ms[i]); bits += 1
        tot += F((-1) ** (bits + 1), l)
    return 1 - tot
def Psi(Z, tau): return tau * (Z - tau) if Z >= 2 * tau else Z * Z / 4
def Fcs(M, X, K, A): return (F(M * K, X) - K) ** 2 / (F(M * K, X) + K * K + F(2 * M * (K * K // 4), (A - 1) * X))
tests = {}; fail = {}; worst = {}
def chk(nm, c, info=None, ratio=None):
    tests[nm] = tests.get(nm, 0) + 1
    if ratio is not None: worst[nm] = max(worst.get(nm, ratio), ratio)
    if not c:
        fail[nm] = fail.get(nm, 0) + 1
        if fail[nm] <= 3: print("FAIL", nm, info, flush=True)
def union(vals, x, M):
    s = set()
    for v in vals: s.update(mults(v, x, M))
    return len(s)
for n in ns:
    lo, hi = math.ceil(CLO * n * n), math.ceil(CHI * n * n) - 1
    Ms = sorted(set(lo + ((hi - lo) * j) // max(1, nM - 1) for j in range(nM)))
    for M in Ms:
        G = gs_list(M, 2 * n - 2); tau = F(M, 2 * n); Gs = set(G)
        small = set(); big = {}; cof = {}; pairs2 = []
        for a in G:
            b = next(d for d in range(1, a + 1) if a % d == 0 and d > tau); c = a // b
            if b < 2 * n:
                small.add(b)
                if c > tau: small.add(c); pairs2.append((min(b, c), max(b, c)))
            else:
                q = next(p for p in range(2, b + 1) if b % p == 0); big[b] = b // q
                cof.setdefault(b, []).append(c)
        small = sorted(small); bigs = sorted(big)
        wins = [0, -1, -(M // 2), random.randrange(10 ** 9), random.randrange(10 ** 12)]
        # ---- DS: D-split on random V and k
        for rep in range(30):
            if len(small) < 2: break
            V = set(random.sample(small, random.randint(2, len(small))))
            k = random.randint(max(2, n - 5), 2 * n)
            Vl = [v for v in V if M < v * k and v < k]; l = len(Vl); p = sum(1 for v in Vl if v * v <= M)
            Dc = sum(1 for (v, w) in pairs2 if v in V and w in V and M < v * k and M < w * k)
            chk('DS D <= p l - p(p-1)/2', Dc <= p * l - p * (p - 1) // 2, (n, M, k, sorted(V)))
        # ---- Y54 and PP on small values
        ac2 = [(v, w) for i, v in enumerate(small) for w in small[i + 1:] if w % v]
        pr2 = [(v, w) for i, v in enumerate(small) for w in small[i + 1:]]
        for L_ in (ac2, pr2):
            if len(L_) > 40: L_[:] = random.sample(L_, 40)
        for x in wins:
            for (v, w) in ac2:
                UV = union((v, w), x, M); yV = F(M, v) + F(M, w)
                chk('Y54 y_V <= (5/4)(|U_V| + 3)', yV <= F(5, 4) * (UV + 3), (n, M, v, w, x), ratio=float(yV / (F(5, 4) * (UV + 3))))
                Ivw = cnt(v * w // math.gcd(v, w), x, M)
                chk('VV |S(v) ∩ S(w)| < 1 + y_V/5 (D2n5)', Ivw < 1 + yV / 5, (n, M, v, w, x))
            for (v, w) in pr2:
                UV = union((v, w), x, M)
                chk('PP |S(v) u S(w)| > 2M/w - 3', UV > F(2 * M, w) - 3, (n, M, v, w, x))
        # ---- CS-bin on real small values (bins of ratio A/(A-1)) and on adversarial sets {g a}
        for A in (2, 3, 5, 8, 12):
            for rep in range(6):
                if not small: break
                x0 = random.choice(small); top = F(A * x0, A - 1)       # bin [x0, x0 A/(A-1)) subset of (x0 - 1/2, ...]
                bin_ = [v for v in small if x0 <= v < top]
                if len(bin_) < 2: continue
                K = random.randint(2, len(bin_)); vals = random.sample(bin_, K); X = max(vals)
                xb = F(x0) - F(1, 2)                                   # bin (xb, xb A/(A-1)] contains vals
                if not all(v <= xb * A / (A - 1) for v in vals): continue
                if M <= X: continue
                Fv = Fcs(M, X, K, A)
                for x in wins[:3]:
                    U = union(vals, x, M); chk('CS real small values', U > Fv, (n, M, A, vals, x), ratio=float(Fv / U))
        for rep in range(20):
            A = random.choice((2, 3, 4, 6, 10)); K = random.randint(2, 7); g = random.randint(1, 30)
            base = random.randint(max(2, K), 60); arr = sorted(random.sample(range(base, base + max(K, base // (A - 1)) + 1), K))
            vals = [g * t for t in arr]; xb = F(g * base) - F(1, 2)
            if not all(v <= xb * A / (A - 1) for v in vals) or M <= max(vals): continue
            Fv = Fcs(M, max(vals), K, A)
            for x in wins:
                U = union(vals, x, M); chk('CS adversarial {g a}', U > Fv, (n, M, A, vals, x), ratio=float(Fv / U))
        if not bigs: continue
        bb = bigs if len(bigs) <= 12 else random.sample(bigs, 12)
        Vs1 = [(v,) for v in small]; Vxv = [(v,) for v in small if v * v > M]
        Vs1 = random.sample(Vs1, min(15, len(Vs1))); Vxv = random.sample(Vxv, min(15, len(Vxv)))
        ac2s = random.sample(ac2, min(15, len(ac2)))
        for x in wins:
            for rep in range(4):
                fam = random.sample(bb, random.randint(1, len(bb))); r = len(fam)
                Y = sum(F(M, b) for b in fam)
                # X1
                mass = sum(F(M * math.gcd(bi, bj), bi * bj) for bi in fam for bj in fam if bi != bj)
                bd = Y * Psi(Y, tau) / M
                chk('X1 sum_{i!=j} G_ij <= Y Psi(Y)/M', mass <= bd, (n, M, fam), ratio=float(mass / bd) if bd else 0)
                # V1
                for (v,) in Vxv:
                    yv = F(M, v); W = Y + yv
                    chk('V1 y_v > tau', yv > tau, (n, M, v))
                    mv = mass + 2 * sum(F(M * math.gcd(b, v), b * v) for b in fam)
                    b1 = tau * Y * (Y + 2 * yv - tau) / M; b2 = tau * W * (W - tau) / M
                    chk('V1 gcd mass <= tau Y(Y+2y_v-tau)/M <= tau W(W-tau)/M', mv <= b1 <= b2, (n, M, v, fam), ratio=float(mv / b2))
                # HS, HO, WZ for one modulus (XV6, D1, D2c) and two moduli (D2n)
                for Ve, q, e, u, dmin in [(V, 1, 1, 2, F(1, 2)) for V in Vs1] + [(V, 2, 3, 4, F(1, 3)) for V in ac2s]:
                    if rep > 1: break
                    yV = sum(F(M, v) for v in Ve)
                    dl = {b: dens([v // math.gcd(v, b) for v in Ve]) for b in fam}
                    for b in fam: chk('HS delta_i >= delta_min', dl[b] >= dmin, (n, M, Ve, b))
                    spare = {}
                    for b in fam:
                        s = big[b]; Si = list(mults(b, x, M))
                        Sp = [t for t in Si if all(t % v for v in Ve)]
                        Ci = [c for c in cof[b] if s <= c <= M // b]
                        chk('HS GS cofactors in [s, y], avoid V', len(Ci) == len(cof[b]) and all(c % (v // math.gcd(v, b)) for c in Ci for v in Ve), (n, M, b))
                        sp = len(Sp) - len(Ci); spare[b] = sp
                        inter = [sum(1 for t in Si if t % v == 0) for v in Ve]
                        Giv = [F(M * math.gcd(b, v), b * v) for v in Ve]
                        chk('HS Bonferroni spare >= s - 1 - sum|S_i ∩ S(v)|', sp >= s - 1 - sum(inter), (n, M, b, Ve, x))
                        chk('HS |S_i ∩ S(v)| < 1 + G_iv', all(I_ < 1 + g_ for I_, g_ in zip(inter, Giv)), (n, M, b, Ve, x))
                        chk('HS density spare >= delta(s-1) - e (one modulus), > (two)', sp >= dl[b] * (s - 1) - e if q == 1 else sp > dl[b] * (s - 1) - e, (n, M, b, Ve, x))
                        for lam in (F(0), F(1, 4), F(1, 2), F(1)):
                            ai = lam + (1 - lam) * dl[b]; E = lam * (1 + q) + (1 - lam) * (e + 1)
                            chk('HS hybrid spare >= a_i s_i - lam sum G_iv - E', sp >= ai * s - lam * sum(Giv) - E, (n, M, b, Ve, x, lam))
                    for lam in (F(0), F(1, 4), F(1, 2), F(1)):
                        a = {b: lam + (1 - lam) * dl[b] for b in fam}; dlam = lam + (1 - lam) * dmin; rho = lam / dlam
                        U = lam + (1 - lam) * u
                        lhs = F(0)
                        for i, bi in enumerate(fam):
                            for bj in fam[i + 1:]:
                                Gm = F(M * math.gcd(bi, bj), bi * bj); lhs += min(a[bi], a[bj]) * Gm
                                l_ = bi * bj // math.gcd(bi, bj)
                                ov = sum(1 for t in mults(l_, x, M) if all(t % v for v in Ve))
                                chk('HO |S_i\' ∩ S_j\'| <= min(a_i,a_j) G_ij + U', ov <= min(a[bi], a[bj]) * Gm + U, (n, M, Ve, bi, bj, x, lam))
                        lhs += lam * sum(F(M * math.gcd(b, v), b * v) for b in fam for v in Ve)
                        Z = Y + 2 * rho * yV; rhs = Psi(Z, tau) / (2 * M) * sum(a[b] * big[b] for b in fam)
                        chk('WZ weighted gcd lemma with Z_rho', lhs <= rhs, (n, M, Ve, fam, lam), ratio=float(lhs / rhs) if rhs else 0)
print("tests:", dict(sorted(tests.items())))
print("total tests:", sum(tests.values()))
print("failures:", fail if fail else 0)
print("max ratios:", {k: round(v, 4) for k, v in worst.items()})
