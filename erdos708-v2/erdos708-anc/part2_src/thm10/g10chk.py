# hall13: real-data guards for the new steps (density-weighted Case 2, Case 1 (v,w) term). Exact integers/Fractions.
# usage: g10chk.py n1,n2,.. nM CLO [CHI]   (M in [CLO n^2, CHI n^2), nM values of M per n)
import sys, random, math
from fractions import Fraction as F
sys.path.insert(0, '..'); sys.dont_write_bytecode = True
from gscore import gs_list
random.seed(13)
ns = [int(x) for x in sys.argv[1].split(',')]; nM = int(sys.argv[2]); CLO = F(sys.argv[3])
CHI = F(sys.argv[4]) if len(sys.argv) > 4 else F(1)
def cnt(p, x, M): return (x + M) // p - x // p          # multiples of p in (x, x+M]
def dens(ms):                                            # avoid density of a list of moduli (<=2), exact
    ms = [d for d in ms]
    if any(d == 1 for d in ms): return F(0)
    if len(ms) == 1: return 1 - F(1, ms[0])
    d1, d2 = ms; l = d1 * d2 // math.gcd(d1, d2)
    return 1 - F(1, d1) - F(1, d2) + F(1, l)
def avoid_iv(a, b, ms):                                  # # t in [a,b] with no modulus dividing t
    return sum(1 for t in range(a, b + 1) if all(t % d for d in ms))
tests = {}; fail = {}; worst = {}
def chk(nm, c, info=None, ratio=None):
    tests[nm] = tests.get(nm, 0) + 1
    if ratio is not None: worst[nm] = max(worst.get(nm, ratio), ratio)
    if not c:
        fail[nm] = fail.get(nm, 0) + 1
        if fail[nm] <= 3: print("FAIL", nm, info, flush=True)
# (T7) pure arithmetic: conditioning on e | t never raises the avoid density (one and two moduli)
for d1 in range(2, 41):
    for d2 in range(d1, 41):
        for e in range(1, 121):
            g1 = d1 // math.gcd(d1, e); g2 = d2 // math.gcd(d2, e)
            chk('T7 dens(d/gcd(d,e)) <= dens(d)', dens([g1, g2]) <= dens([d1, d2]) and dens([g1]) <= dens([d1]), (d1, d2, e))
        chk('T7 two-moduli density >= 1/3', dens([d1, d2]) >= F(1, 3), (d1, d2))
for n in ns:
    Ms = sorted(set(math.ceil(CLO * n * n) + ((math.ceil(CHI * n * n) - math.ceil(CLO * n * n)) * j) // nM for j in range(nM)))
    for M in Ms:
        G = gs_list(M, 2 * n - 2); tau = F(M, 2 * n)
        if not G: continue
        small = set(); big = {}; cof = {}
        for a in G:
            b = next(d for d in range(1, a + 1) if a % d == 0 and d > tau); c = a // b
            if b < 2 * n:
                small.add(b)
                if c > tau: small.add(c)
            else:
                q = next(p for p in range(2, b + 1) if b % p == 0); big[b] = b // q
                cof.setdefault(b, []).append(c)
        small = sorted(small); bigs = sorted(big)
        for b in bigs:
            for c in cof[b]:
                chk('T1 no small value divides a big-beta element', all((b * c) % v for v in small), (n, M, b, c))
                chk('T1 s <= c <= y', big[b] <= c <= M // b, (n, M, b, c))
        wins = [0, -1, -(M // 2), -(M // 3), random.randrange(10 ** 9), random.randrange(10 ** 12)]
        Vs = [(v,) for v in small]
        prs = [(v, w) for i, v in enumerate(small) for w in small[i + 1:]]
        if len(prs) > 200: prs = random.sample(prs, 200)
        Vs += prs
        for V in Vs:
            chain = len(V) == 2 and V[1] % V[0] == 0
            Ve = (V[0],) if chain else V                  # U_V = S(v) for a chain
            nmod = len(Ve); err = 3 if nmod == 2 else 1; unit = 4 if nmod == 2 else 2
            if len(V) == 2 and not chain:
                v, w = V; l = v * w // math.gcd(v, w)
                for x in wins: chk('T5 |S(v)∩S(w)| <= 1 + y_v/3 (non-chain)', cnt(l, x, M) <= 1 + F(M, 3 * v), (n, M, v, w, x))
            mods = {b: [v // math.gcd(v, b) for v in Ve] for b in bigs}
            dl = {b: dens(mods[b]) for b in bigs}
            for b in bigs:
                s = big[b]; y = M // b
                chk('T2 d_v >= 2', all(d >= 2 for d in mods[b]), (n, M, V, b))
                chk('T2 delta >= 1/3 (1/2 one modulus)', dl[b] >= (F(1, 3) if nmod == 2 else F(1, 2)), (n, M, V, b))
                Cb = [c for c in cof[b]]                  # GS-demand: all GS cofactors of b (any A uses a subset)
                av_lo = avoid_iv(s, y, mods[b])
                chk('T2 GS cofactors avoid moduli and lie in [s,y]', all(s <= c <= y and all(c % d for d in mods[b]) for c in Cb), (n, M, V, b))
                a1 = avoid_iv(1, s - 1, mods[b])
                chk('T2 avoid[1,s-1] >= delta(s-1) - 1', a1 >= dl[b] * (s - 1) - 1, (n, M, V, b))
                for x in wins:
                    t0 = x // b + 1; t1 = (x + M) // b
                    Sp = avoid_iv(t0, t1, mods[b])
                    chk('T2 |S_i\'| - #avoid[s,y] >= avoid[1,s-1] - nmod', Sp - av_lo >= a1 - nmod, (n, M, V, b, x))
                    chk('T2 spare >= delta(s-1) - err', Sp - len(Cb) >= dl[b] * (s - 1) - err, (n, M, V, b, x))
            # pairs of big classes and families
            bb = bigs if len(bigs) <= 14 else random.sample(bigs, 14)
            for x in wins[:4]:
                for i, bi in enumerate(bb):
                    for bj in bb[i + 1:]:
                        g = math.gcd(bi, bj); l = bi * bj // g; Gm = F(M * g, bi * bj)
                        u0 = x // l + 1; u1 = (x + M) // l; Lp = u1 - u0 + 1
                        m2 = [v // math.gcd(v, l) for v in Ve]
                        ov = avoid_iv(u0, u1, m2)
                        dij = min(dl[bi], dl[bj]); dp = dens(m2)
                        chk('T3 delta\' <= min(delta_i, delta_j)', dp <= dij, (n, M, V, bi, bj))
                        chk('T3 overlap <= delta\' L\' + nmod', ov <= dp * Lp + nmod, (n, M, V, bi, bj, x))
                        chk('T3 overlap <= delta_ij G + unit', ov <= dij * Gm + unit, (n, M, V, bi, bj, x))
                        chk('T3 g <= min(s_i,s_j)', g <= min(big[bi], big[bj]), (n, M, bi, bj))
                # families: random subsets of big classes
                for rep in range(6):
                    fam = random.sample(bb, random.randint(2, len(bb))) if len(bb) >= 2 else bb
                    if len(fam) < 2: continue
                    Y = sum(F(M, b) for b in fam)
                    Psi = tau * (Y - tau) if Y >= 2 * tau else Y * Y / 4
                    th = Psi / (2 * M)
                    mass = sum(min(dl[bi], dl[bj]) * F(M * math.gcd(bi, bj), bi * bj) for i, bi in enumerate(fam) for bj in fam[i + 1:])
                    rhs = th * sum(dl[b] * big[b] for b in fam)
                    chk('T4 weighted gcd mass <= theta Sum delta s', mass <= rhs, (n, M, V, fam), ratio=float(mass / rhs) if rhs else 0)
                    r = len(fam)
                    tot = 0
                    for i, bi in enumerate(fam):
                        for bj in fam[i + 1:]:
                            l = bi * bj // math.gcd(bi, bj); u0 = x // l + 1; u1 = (x + M) // l
                            tot += avoid_iv(u0, u1, [v // math.gcd(v, l) for v in Ve])
                    chk('T6 Sum overlaps <= unit r(r-1)/2 + theta Sum delta s', tot <= F(unit * r * (r - 1), 2) + rhs, (n, M, V, fam, x))
                    chk('T6 Jensen Sum s >= r^1.5 sqrt(M/Y)', sum(big[b] for b in fam) ** 2 >= r ** 3 * M / Y, (n, M, fam))
print("tests:", dict(sorted(tests.items())))
print("failures:", fail if fail else 0)
print("max ratio weighted gcd mass / theta-bound:", worst)
