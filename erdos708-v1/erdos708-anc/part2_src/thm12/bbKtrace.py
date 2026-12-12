# hall15: soundness trace for bbK.py with K = 5 (same method as bb4trace.py).  For actual 4-antichains V, follow the unique DFS path that V takes
# (forced pairs, fraction if beta <= B, '*' otherwise) and check: no node on the path is declared infeasible, and
# every node bound is <= the exact v4*E(V) (computed independently by inclusion-exclusion over all 15 subsets).
import sys, math, random, itertools
from fractions import Fraction as Fr
sys.dont_write_bytecode = True
import bbK as bb4
def lcm(a, b): return a * b // math.gcd(a, b)
def F_exact(V):
    V = sorted(V); tot = Fr(0)
    for r in range(1, len(V) + 1):
        for S in itertools.combinations(V, r):
            l = 1
            for x in S: l = lcm(l, x)
            tot += Fr((-1) ** (r + 1), l)
    return V[-1] * tot
def trace(V, B):
    V = sorted(V); bb4.setB(B)
    rat = {}; star = set(); worst = None
    for idx in range(len(bb4.PAIRS) + 1):
        lb = bb4.bound(rat, star, set(bb4.PAIRS[idx:]))
        if lb is None: return ('infeasible', idx)
        worst = lb if worst is None else max(worst, lb)
        if lb > F_exact(V): return ('unsound', idx, lb)
        if idx == len(bb4.PAIRS): break
        i, j = bb4.PAIRS[idx]
        comp = bb4.components(rat)
        if comp[i][0] == comp[j][0]: continue
        r = Fr(V[j], V[i])
        if r.numerator <= B: rat[(i, j)] = r
        else: star.add((i, j))
    return ('ok', worst)
random.seed(15)
cnt = 0; bad = 0; tight = 0
def test(V, B):
    global cnt, bad, tight
    V = sorted(V)
    if len(set(V)) < len(V) or any(b % a == 0 for a, b in itertools.combinations(V, 2)): return
    cnt += 1; r = trace(V, B)
    if r[0] != 'ok':
        bad += 1
        if bad <= 5: print('FAIL', V, B, r)
    elif r[1] == F_exact(V): tight += 1
bb4.setK(5)
N = int(sys.argv[1]) if len(sys.argv) > 1 else 22
for top in range(5, N + 1):
    for S in itertools.combinations(range(2, top), 4):
        test(list(S) + [top], 8)
for _ in range(6000):         # random antichains with large values and shared structure
    g = random.choice([1, 2, 6, 12, 30, 60, 210, 2520])
    base = [random.randrange(2, 400) for _ in range(5)]
    V = [g * b * random.choice([1, 1, 2, 3, 5, 7, 11]) for b in base]
    test(V, random.choice([8, 12]))
for _ in range(6000):
    V = [random.randrange(10 ** 5, 10 ** 7) for _ in range(5)]
    test(V, 8)
print('traced', cnt, 'antichains; failures', bad, '; paths ending with bound = exact F:', tight)
