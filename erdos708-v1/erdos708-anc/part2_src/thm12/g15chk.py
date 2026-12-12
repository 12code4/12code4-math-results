# hall15: real-data guards for Theorem 12's new steps.  Exact integers/Fractions.
#  K*: Lemma K4 on 4-antichains of small values (any ratio), every tested window;
#  H*: Lemma HS with arbitrary chain partners (V = all small multiples of an antichain V_min, |V_min| = 1, 2, 3);
#  A*: pure arithmetic (Harris product inequality; chain rule identity; F >= 71/20 on all 4-antichains, max <= 60).
# usage: g15chk.py n1,n2,.. nM CLO CHI
import sys, random, math, itertools
from fractions import Fraction as F
sys.dont_write_bytecode = True
sys.path.insert(0, '..')
from gscore import gs_list
random.seed(1515)
ns = [int(x) for x in sys.argv[1].split(',')]; nM = int(sys.argv[2]); CLO = F(sys.argv[3]); CHI = F(sys.argv[4])
def lcm(a, b): return a * b // math.gcd(a, b)
def lcml(xs):
    l = 1
    for x in xs: l = lcm(l, x)
    return l
def cnt(p, x, M): return (x + M) // p - x // p
DC = {}
def dens(ms):
    key = tuple(sorted(ms))
    if key in DC: return DC[key]
    tot = F(0)
    for r in range(len(ms) + 1):
        for S in itertools.combinations(ms, r): tot += F((-1) ** r, lcml(S))
    DC[key] = tot; return tot
def avoid_iv(a, b, ms): return sum(1 for t in range(a, b + 1) if all(t % d for d in ms))
def union_win(V, x, M):
    tot = 0
    for r in range(1, len(V) + 1):
        for S in itertools.combinations(V, r): tot += (-1) ** (r + 1) * cnt(lcml(S), x, M)
    return tot
def Fval(V):
    V = sorted(V); return V[-1] * (1 - dens(V))
tests = {}; fail = {}; worst = {}
def chk(nm, c, info=None, ratio=None):
    tests[nm] = tests.get(nm, 0) + 1
    if ratio is not None: worst[nm] = max(worst.get(nm, ratio), ratio)
    if not c:
        fail[nm] = fail.get(nm, 0) + 1
        if fail[nm] <= 3: print("FAIL", nm, info, flush=True)
# ---- arithmetic
for _ in range(20000):
    A = [random.randrange(2, 40) for _ in range(random.randint(1, 3))]
    Bm = [random.randrange(2, 40) for _ in range(random.randint(1, 3))]
    chk('A1 Harris f(A u B) >= f(A) f(B)', dens(A + Bm) >= dens(A) * dens(Bm), (A, Bm))
for ms in itertools.combinations_with_replacement(range(3, 61), 2):
    chk('A2 f(2 moduli >= 3) >= 1/2', dens(list(ms)) >= F(1, 2), ms)
for top in range(5, 61):
    for S in itertools.combinations(range(2, top), 3):
        V = list(S) + [top]
        if any(b % a == 0 for a, b in itertools.combinations(V, 2)): continue
        fv = Fval(V)
        cr = sum(F(top, V[i]) * dens([V[j] // math.gcd(V[i], V[j]) for j in range(i + 1, 4)]) for i in range(4))
        chk('A3 chain rule F = sum x_i f_i', fv == cr, V)
        chk('A4 F(V) >= 71/20 (all 4-antichains, max <= 60)', fv >= F(71, 20), V, ratio=-float(fv))
# ---- real data
for n in ns:
    Ms = sorted(set(math.ceil(CLO * n * n) + ((math.ceil(CHI * n * n) - math.ceil(CLO * n * n)) * j) // nM for j in range(nM)))
    for M in Ms:
        G = gs_list(M, 2 * n - 2); tau = F(M, 2 * n)
        if not G: continue
        small = set(); pieces = {}
        for a in G:
            b = next(d for d in range(1, a + 1) if a % d == 0 and d > tau); c = a // b
            if b < 2 * n:
                small.add(b); hp = [b] + ([c] if c > tau else [])
                if c > tau: small.add(c)
                pieces[a] = hp
        small = sorted(small)
        wins = [0, -1, -(M // 2), -(M // 3), random.randrange(10 ** 9), random.randrange(10 ** 12)]
        # Lemma K4
        quads = [Q for Q in itertools.combinations(small, 4) if not any(b % a == 0 for a, b in itertools.combinations(Q, 2))] if len(small) <= 60 else []
        if not quads:
            for _ in range(3000):
                Q = tuple(sorted(random.sample(small, 4)))
                if not any(b % a == 0 for a, b in itertools.combinations(Q, 2)): quads.append(Q)
            quads = list(set(quads))
        if len(quads) > 200: quads = random.sample(quads, 200)
        for Q in quads:
            fv = Fval(Q); v4 = Q[3]
            chk('K1 F(V) >= 71/20', fv >= F(71, 20), Q)
            fs = [dens([Q[j] // math.gcd(Q[i], Q[j]) for j in range(i + 1, 4)]) for i in range(4)]
            for x in wins:
                tot = 0
                for i in range(4):
                    ms = [Q[j] // math.gcd(Q[i], Q[j]) for j in range(i + 1, 4)]
                    t0 = x // Q[i] + 1; t1 = (x + M) // Q[i]; L = t1 - t0 + 1
                    av = avoid_iv(t0, t1, ms); tot += av
                    chk('K2 |J_i| >= floor(M/v_i)', L >= M // Q[i], (n, M, Q, x))
                    chk('K3 #avoid(J_i) > f_i|J_i| - (2^m_i - 1) (m_i >= 1), = |J_i| (m_i = 0)', (av > fs[i] * L - (2 ** len(ms) - 1)) if ms else av == L, (n, M, Q, x, i))
                U = union_win(list(Q), x, M)
                chk('K4 union = sum of chain-rule terms', U == tot, (n, M, Q, x))
                chk('K5 union > F M/v4 - 15', U > fv * F(M, v4) - 15, (n, M, Q, x))
                chk('K6 union > (71/20) M/(2n-1) - 15', U > F(71 * M, 20 * (2 * n - 1)) - 15, (n, M, Q, x), ratio=float((F(71 * M, 20 * (2 * n - 1)) - 15) / U))
                if 71 * M >= 20 * (2 * n - 1) * (n + 15): chk('K7 (K4 cond) => union >= n+1', U >= n + 1, (n, M, Q, x))
        # Lemma HS with arbitrary partners
        astar_low = lambda t: not (((2 * n - 1) * t) ** 2 * 2 * n > M ** 3)     # t <= a*
        for mp in (1, 2, 3):
            Vs = [Q for Q in itertools.combinations(small, mp) if not any(b % a == 0 for a, b in itertools.combinations(Q, 2))]
            if len(Vs) > 80: Vs = random.sample(Vs, 80)
            for Vm in Vs:
                Vfull = [w for w in small if any(w % v == 0 for v in Vm)]
                dem = sum(sum(1 for p in hp if p in Vfull) for a, hp in pieces.items())
                Dg = sum(1 for a, hp in pieces.items() if len(hp) == 2 and all(p in Vfull for p in hp))
                U0 = union_win(list(Vm), 0, M)
                low = sum(1 for t in range(1, M + 1) if astar_low(t) and any(t % v == 0 for v in Vm))
                chk('H1 GS demand <= |U0 ∩ (a*,M]| + D (any partners)', dem <= U0 - low + Dg, (n, M, Vm))
                chk('H2 U_V = U_Vmin', all(union_win(Vfull, x, M) == union_win(list(Vm), x, M) for x in wins[:2]) if len(Vfull) <= 6 else True, (n, M, Vm))
                for x in wins:
                    uw = union_win(list(Vm), x, M)
                    chk('H3 window loss <= 2^(m-1) - 1', uw >= U0 - (2 ** (mp - 1) - 1), (n, M, Vm, x))
                    if Dg <= 1 and low >= 1 + (2 ** (mp - 1) - 1): chk('H4 HS conclusion: demand <= window union', dem <= uw, (n, M, Vm, x))
print("tests:", dict(sorted(tests.items())))
print("total tests:", sum(tests.values()))
print("failures:", fail if fail else 0)
print("max ratios:", worst)
