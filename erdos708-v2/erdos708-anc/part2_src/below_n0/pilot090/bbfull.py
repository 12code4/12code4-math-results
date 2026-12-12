# empirical check of Lemma F's pruning (not part of the certificate): at small n, enumerate ALL antichains W of
# small values without pruning and apply Prop R to (W, U(W)) whenever |U(W)| >= 3; count non-certified.
import sys, ref
from math import gcd
def run(n, M):
    D = ref.Data(n, M); C = ref.Cert(D); sm = D.small; s = len(sm); M_ = M
    cnt = {'S': 0, 'F': 0, 'C': 0, 'X': 0}; nodes = [0]
    def dfs(W, LB, start):
        nodes[0] += 1
        if W:
            V = sorted(set(y for w in W for y in sm if y % w == 0))
            if len(V) >= 3:
                TV, E2V = D.TE(V); cnt[C.test(W, LB, TV, E2V)] += 1
        for j in range(start, s):
            x = sm[j]
            if any(x % w == 0 for w in W): continue
            add = M_ // x - sum(-(-M_ // (x // gcd(x, w) * w)) for w in W)
            dfs(W + [x], LB + max(0, add), j + 1)
    dfs([], 0, 0)
    return nodes[0], cnt
for line in open(sys.argv[1]):
    n, M, mask = map(int, line.split())
    if not mask & 32: continue
    print(n, M, *run(n, M), flush=True)
