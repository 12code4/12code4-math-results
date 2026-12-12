# Referee soundness trace: load bb22's definitions (not its search), follow the path of actual antichains W
# through the tree, and check: every node on the path feasible, bd <= F(W); the end node pruned.
import sys, math, random, itertools
from fractions import Fraction as F
ARGS = list(sys.argv); src = open(ARGS[1]).read().split("st = dict(")[0]
K, Q, B = 5, F(109, 25), 18
sys.argv = ['bb22', str(K), str(Q), str(B)]
g = {}; exec(compile(src, 'bb22defs', 'exec'), g)
def Fexact(W):
    tot = F(0)
    for r in range(1, len(W) + 1):
        for S in itertools.combinations(W, r):
            l = 1
            for x in S: l = l * x // math.gcd(l, x)
            tot += F((-1) ** (r + 1), l)
    return max(W) * tot
def path(W):
    W = sorted(W); rat = {}; star = set(); out = []
    for idx in range(len(g['PAIRS']) + 1):
        lb = g['bound'](idx, rat, frozenset(star)); out.append(lb)
        if lb is None or lb >= Q or idx == len(g['PAIRS']): return out
        i, j = g['PAIRS'][idx]
        comp, _ = g['components'](rat)
        if comp[i] == comp[j]: continue
        r = F(W[j], W[i])
        if r.numerator <= B: rat[(i, j)] = r
        else: star.add((i, j))
random.seed(int(ARGS[2])); N = int(ARGS[3])
cnt = bad = 0; minslack = None
tests = [(18, 24, 27, 28, 30)]
while len(tests) < N:
    top = random.choice([30, 60, 120, 400, 2000, 10**5])
    W = sorted(random.sample(range(2, top + 1), 5))
    if any(W[j] % W[i] == 0 for i in range(5) for j in range(i + 1, 5)): continue
    tests.append(tuple(W))
for W in tests:
    FW = Fexact(W); out = path(W); cnt += 1
    ok = all(b is not None and b <= FW for b in out) and out[-1] >= Q
    if not ok: bad += 1; print('FAIL', W, FW, out)
    s = FW - max(out)
    if minslack is None or s < minslack[0]: minslack = (s, W)
print('traced', cnt, 'antichains; failures', bad, '; min F - max bd on path =', minslack[0], float(minslack[0]), 'at', minslack[1])
