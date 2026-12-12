# hall14: real-data guards for Theorem 11's new steps. Exact integers/Fractions.
#  Q*: Quadruple Lemma (antichains of 4 small values in (2n/3, 2n), every window tested);
#  D3*: Prop D3 steps for antichain triples V_min of small values against the big-beta classes;
#  H3*: Hall for small values alone via the own-element count, V_min triple (+ chain partners);
#  A*: pure arithmetic (f >= 2/5 for three moduli >= 3; f >= 4/15 for three moduli >= 2; conditioning lemma; 4-antichain density).
# usage: g11chk.py n1,n2,.. nM CLO [CHI]
import sys, random, math, itertools
from fractions import Fraction as F
sys.dont_write_bytecode = True
sys.path.insert(0, '..')
from gscore import gs_list
random.seed(14)
ns = [int(x) for x in sys.argv[1].split(',')]; nM = int(sys.argv[2]); CLO = F(sys.argv[3])
CHI = F(sys.argv[4]) if len(sys.argv) > 4 else F(1)
def lcm(a, b): return a * b // math.gcd(a, b)
def lcml(xs):
    l = 1
    for x in xs: l = lcm(l, x)
    return l
def cnt(p, x, M): return (x + M) // p - x // p
def dens(ms):                                    # exact avoid density of a list of moduli (inclusion-exclusion)
    tot = F(0)
    for r in range(len(ms) + 1):
        for S in itertools.combinations(ms, r):
            tot += F((-1) ** r, lcml(S))
    return tot
def avoid_iv(a, b, ms): return sum(1 for t in range(a, b + 1) if all(t % d for d in ms))
def union_win(V, x, M):                          # |U_V ∩ (x, x+M]| exactly by inclusion-exclusion
    tot = 0
    for r in range(1, len(V) + 1):
        for S in itertools.combinations(V, r):
            tot += (-1) ** (r + 1) * cnt(lcml(S), x, M)
    return tot
def E2(V): return sum(F(1, v) for v in V) - sum(F(1, lcm(a, b)) for a, b in itertools.combinations(V, 2))
tests = {}; fail = {}; worst = {}
def chk(nm, c, info=None, ratio=None):
    tests[nm] = tests.get(nm, 0) + 1
    if ratio is not None: worst[nm] = max(worst.get(nm, ratio), ratio)
    if not c:
        fail[nm] = fail.get(nm, 0) + 1
        if fail[nm] <= 3: print("FAIL", nm, info, flush=True)
# ---- pure arithmetic
for ms in itertools.combinations_with_replacement(range(3, 41), 3):
    chk('A1 f(3 moduli >= 3) >= 2/5', dens(list(ms)) >= F(2, 5), ms)
for ms in itertools.combinations_with_replacement(range(2, 31), 3):
    chk('A2 f(3 moduli >= 2) >= 4/15', dens(list(ms)) >= F(4, 15), ms)
for ms in itertools.combinations_with_replacement(range(2, 13), 3):
    for e in range(1, 61):
        chk('A3 f(d/gcd(d,e)) <= f(d), 3 moduli', dens([d // math.gcd(d, e) for d in ms]) <= dens(list(ms)), (ms, e))
for top in range(4, 49):
    cands = [x for x in range(top // 3 + 1, top) if top % x and 3 * x > top]
    for S in itertools.combinations(cands, 3):
        V = sorted(list(S) + [top])
        if any(b % a == 0 for a, b in itertools.combinations(V, 2)): continue
        v1 = V[0]; T3 = V[1:]
        b = [w // math.gcd(v1, w) for w in T3]
        chk('A4 moduli b_1j >= 3', min(b) >= 3, V)
        exact = dens([1]) - dens(V)                 # density of the union = 1 - avoid density of V
        exact = 1 - dens(V)
        chk('A4 E(V) = E(T) + f(b)/v1 >= E2(T) + (2/5)/v1', exact >= E2(T3) + F(2, 5) / v1 and exact == (1 - dens(T3)) + dens(b) / v1, V)
        chk('A4 v4*E(V) > 3', top * exact > 3, V, ratio=-float(top * exact))
# ---- real data
for n in ns:
    Ms = sorted(set(math.ceil(CLO * n * n) + ((math.ceil(CHI * n * n) - math.ceil(CLO * n * n)) * j) // nM for j in range(nM)))
    for M in Ms:
        G = gs_list(M, 2 * n - 2); tau = F(M, 2 * n)
        if not G: continue
        small = set(); big = {}; cof = {}; pieces = {}
        for a in G:
            b = next(d for d in range(1, a + 1) if a % d == 0 and d > tau); c = a // b
            if b < 2 * n:
                small.add(b); hp = [b] + ([c] if c > tau else [])
                if c > tau: small.add(c)
                pieces[a] = hp
            else:
                q = next(p for p in range(2, b + 1) if b % p == 0); big[b] = b // q
                cof.setdefault(b, []).append(c)
        small = sorted(small); bigs = sorted(big)
        astar = F(M) * 0  # a* via exact form: a > a*  <=>  ((2n-1)a)^2 2n > M^3
        wins = [0, -1, -(M // 2), -(M // 3), random.randrange(10 ** 9), random.randrange(10 ** 12)]
        # Quadruple Lemma on antichains of 4 small values in (2n/3, 2n)
        hi = [v for v in small if 3 * v > 2 * n]
        quads = [Q for Q in itertools.combinations(hi, 4) if not any(b % a == 0 for a, b in itertools.combinations(Q, 2))]
        if len(quads) > 150: quads = random.sample(quads, 150)
        for Q in quads:
            v1 = Q[0]; T3 = Q[1:]; bm = [w // math.gcd(v1, w) for w in T3]
            fb = dens(bm)
            chk('Q1 f(b) >= 2/5', fb >= F(2, 5), Q)
            for x in wins:
                t0 = x // v1 + 1; t1 = (x + M) // v1
                av = avoid_iv(t0, t1, bm)
                chk('Q2 #avoid(J) > f|J| - 7', av > fb * (t1 - t0 + 1) - 7, (n, M, Q, x))
                uT = union_win(T3, x, M); uQ = union_win(list(Q), x, M)
                chk('Q3 U_T > 21M/(16n) - 6', uT > F(21 * M, 16 * n) - 6, (n, M, Q, x))
                chk('Q4 U_Q = U_T + #avoid(J)', uQ == uT + av, (n, M, Q, x))
                chk('Q5 U_Q > (121/80)M/n - 67/5', uQ > F(121 * M, 80 * n) - F(67, 5), (n, M, Q, x), ratio=float(F(121 * M, 80 * n) / uQ))
        # antichain triples (D3 and H3)
        tri = [Q for Q in itertools.combinations(small, 3) if not any(b % a == 0 for a, b in itertools.combinations(Q, 2))]
        if len(tri) > 120: tri = random.sample(tri, 120)
        for V in tri:
            Vfull = sorted(set(V) | {2 * v for v in V if 2 * v in small})
            # H3: own-element count, window loss <= 3, Hall for small values alone (GS demand, D counted)
            dem = sum(sum(1 for p in hp if p in Vfull) for a, hp in pieces.items() if any(p in Vfull for p in hp))
            U0 = union_win(list(V), 0, M)
            low = sum(1 for t in range(1, M + 1) if any(t % v == 0 for v in V) and not (((2 * n - 1) * t) ** 2 * 2 * n > M ** 3))
            Dg = sum(1 for a, hp in pieces.items() if len(hp) == 2 and all(p in Vfull for p in hp))
            chk('H3 GS demand <= |U0 ∩ (a*,M]| + D', dem <= U0 - low + Dg, (n, M, V))
            for x in wins:
                uw = union_win(list(V), x, M)
                chk('H3 window loss <= 3', uw >= U0 - 3, (n, M, V, x))
            # antichain pairs: (v,w) overlap bound used in (J7)
            for v, w in itertools.combinations(V, 2):
                l = lcm(v, w)
                for x in wins[:3]: chk('D3a |S(v)∩S(w)| < 1 + y_v/3', cnt(l, x, M) < 1 + F(M, 3 * v), (n, M, v, w, x))
            mods = {b: [v // math.gcd(v, b) for v in V] for b in bigs}
            dl = {b: dens(mods[b]) for b in bigs}
            for b in bigs:
                s = big[b]; y = M // b
                chk('D3b d_iv >= 2 and delta >= 4/15', all(d >= 2 for d in mods[b]) and dl[b] >= F(4, 15), (n, M, V, b))
                chk('D3b Lemma A: GS cofactors avoid moduli, in [s,y]', all(s <= c <= y and all(c % d for d in mods[b]) for c in cof[b]), (n, M, V, b))
                a1 = avoid_iv(1, s - 1, mods[b]); avsy = avoid_iv(s, y, mods[b])
                chk('D3c avoid[1,s-1] > delta(s-1) - 3', a1 > dl[b] * (s - 1) - 3, (n, M, V, b))
                for x in wins:
                    Sp = avoid_iv(x // b + 1, (x + M) // b, mods[b])
                    chk('D3c |S_i\'| - #avoid[s,y] >= avoid[1,s-1] - 4', Sp - avsy >= a1 - 4, (n, M, V, b, x))
                    chk('D3c spare > delta(s-1) - 7', Sp - len(cof[b]) > dl[b] * (s - 1) - 7, (n, M, V, b, x))
            bb = bigs if len(bigs) <= 12 else random.sample(bigs, 12)
            for x in wins[:4]:
                for i, bi in enumerate(bb):
                    for bj in bb[i + 1:]:
                        g = math.gcd(bi, bj); l = bi * bj // g; Gm = F(M * g, bi * bj)
                        u0 = x // l + 1; u1 = (x + M) // l; Lp = u1 - u0 + 1
                        m2 = [v // math.gcd(v, l) for v in V]; ov = avoid_iv(u0, u1, m2); dp = dens(m2)
                        dij = min(dl[bi], dl[bj])
                        chk('D3d delta\' <= min(delta_i, delta_j)', dp <= dij, (n, M, V, bi, bj))
                        chk('D3d overlap < delta\' L\' + 7', ov < dp * Lp + 7, (n, M, V, bi, bj, x))
                        chk('D3d overlap <= min delta G + 8', ov <= dij * Gm + 8, (n, M, V, bi, bj, x))
                for rep in range(4):
                    if len(bb) < 2: break
                    fam = random.sample(bb, random.randint(2, len(bb)))
                    Y = sum(F(M, b) for b in fam)
                    Psi = tau * (Y - tau) if Y >= 2 * tau else Y * Y / 4
                    th = Psi / (2 * M); rhs = th * sum(dl[b] * big[b] for b in fam)
                    mass = sum(min(dl[bi], dl[bj]) * F(M * math.gcd(bi, bj), bi * bj) for i, bi in enumerate(fam) for bj in fam[i + 1:])
                    chk('D3e weighted gcd mass <= theta Sum delta s', mass <= rhs, (n, M, V, fam), ratio=float(mass / rhs) if rhs else 0)
                    r = len(fam); tot = 0
                    for i, bi in enumerate(fam):
                        for bj in fam[i + 1:]:
                            l = lcm(bi, bj); tot += avoid_iv(x // l + 1, (x + M) // l, [v // math.gcd(v, l) for v in V])
                    chk('D3e Sum overlaps <= 4 r(r-1) + theta Sum delta s', tot <= 4 * r * (r - 1) + rhs, (n, M, V, fam, x))
print("tests:", dict(sorted(tests.items())))
print("total tests:", sum(tests.values()))
print("failures:", fail if fail else 0)
print("max ratios:", worst)
