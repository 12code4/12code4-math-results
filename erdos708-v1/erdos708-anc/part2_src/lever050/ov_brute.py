# lever050 (Claude, 2026-12-05): brute-force sanity check of Lemma OV (NOT a proof; the proof is in the note s.1).
# For random n, M, windows I = (N, N+M], moduli beta >= 2n and 4-antichains V in [2, 2n-1]: check
#   |S(beta) & U_V| < y s (D - N_P) + 7  for every Hamiltonian path P, and  < (1 - R/4) s y D + 7,
# with y = M/beta, s = largest proper divisor of beta, exact rationals.  usage: ov_brute.py trials seed
import sys, random, itertools
from fractions import Fraction as F
from math import gcd
def lcm(a, b): return a * b // gcd(a, b)
def lpd(b):
    p = 2
    while p * p <= b:
        if b % p == 0: return b // p
        p += 1
    return 1
trials, seed = int(sys.argv[1]), int(sys.argv[2]); rnd = random.Random(seed)
worst = F(-10**9); worst_case = None; done = 0
while done < trials:
    n = rnd.randint(5, 60); M = rnd.randint(n * n // 3, 2 * n * n); N = rnd.randint(0, 10**6)
    V = sorted(rnd.sample(range(2, 2 * n), 4))
    if any(a != b and b % a == 0 for a in V for b in V): continue
    beta = rnd.randint(2 * n, 6 * n); s = lpd(beta); y = F(M, beta)
    cnt = sum(1 for x in range(N + 1, N + M + 1) if x % beta == 0 and any(x % v == 0 for v in V))
    D = sum(F(1, v) for v in V); Nv = sum(F(1, lcm(a, b)) for a, b in itertools.combinations(V, 2)); R = 2 * Nv / D
    for P in itertools.permutations(V):
        if P[0] > P[-1]: continue
        NP = sum(F(1, lcm(P[i], P[i + 1])) for i in range(3))
        gap = cnt - (y * s * (D - NP) + 7)
        if gap > worst: worst, worst_case = gap, (n, M, N, beta, V, P)
        assert gap < 0, (n, M, N, beta, V, P, cnt)
    assert cnt < (1 - R / 4) * s * y * D + 7
    done += 1
print('Lemma OV brute force: %d random (n, M, window, beta, V), every Hamiltonian path: 0 violations; max of '
      'count - bound = %.4f at %s' % (trials, float(worst), worst_case))
# step 3 alone (no +7 slack), exact: sum h_v/v - sum_P lcm(h_v,h_w)/lcm(v,w) <= s (D - N_P), random beta >= 2n, V, all P
worst3 = F(-10**9); cnt3 = 0
while cnt3 < trials:
    n = rnd.randint(5, 200); V = sorted(rnd.sample(range(2, 2 * n), 4))
    if any(a != b and b % a == 0 for a in V for b in V): continue
    beta = rnd.randint(2 * n, 20 * n)
    if rnd.random() < 0.5: beta = lcm(lcm(V[0], V[1]), rnd.choice(V[2:])) * rnd.randint(1, 3)   # many large gcds
    if beta < 2 * n: continue
    s = lpd(beta); h = {v: gcd(beta, v) for v in V}
    for P in itertools.permutations(V):
        if P[0] > P[-1]: continue
        lhs = sum(F(h[v], v) for v in V) - sum(F(lcm(h[P[i]], h[P[i + 1]]), lcm(P[i], P[i + 1])) for i in range(3))
        rhs = s * (sum(F(1, v) for v in V) - sum(F(1, lcm(P[i], P[i + 1])) for i in range(3)))
        assert lhs <= rhs, (beta, V, P); worst3 = max(worst3, (lhs - rhs) / rhs)
    cnt3 += 1
print('Lemma OV step 3 (exact, no slack): %d random (beta, V), every Hamiltonian path: 0 violations; max (lhs-rhs)/rhs = %.4f'
      % (trials, float(worst3)))
