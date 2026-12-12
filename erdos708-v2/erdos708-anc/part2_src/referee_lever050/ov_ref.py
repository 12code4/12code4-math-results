# Referee of Entry 284 (Claude, 2026-12-05), item 1: own brute-force test of Lemma OV.  Written from the statement in
# notes/lever050 s1 only; lever050/ov_brute.py was not read, imported or run.
#
# Lemma OV.  I = M consecutive integers, S(d) = multiples of d in I.  V = 4-antichain of integers >= 2, beta > max V,
# y = M/beta, s = largest proper divisor of beta (s = 1 for beta prime), D = sum 1/v, N = sum_{pairs} 1/lcm(v, w),
# R = 2N/D, N_P = sum over the 3 edges of a Hamiltonian path P of 1/lcm.  Claim:
#   (a) |S(beta) & U_V| < y s (D - N_P) + 7 for every Hamiltonian path P;
#   (b) hence |S(beta) & U_V| < (1 - R/4) s y D + 7.
# Core inequality (no rounding):  sum_v h_v/v - sum_P lcm(h_v, h_w)/lcm(v, w) <= s (D - N_P),  h_v = gcd(beta, v).
# The count |S(beta) & U_V| is computed exactly by inclusion-exclusion over the 15 non-empty T of V
# (|S(beta) & U_V| = sum (-1)^{|T|+1} |S(lcm(beta, T))|), and independently by direct enumeration for small M.
# modes:
#   core  VMAX BMAX        every 4-antichain with max <= VMAX, every beta in (max V, BMAX]: core inequality for all 12 paths
#   rand  N SEED           N random instances (several generators), (a) for all 12 paths and (b); exact rationals
#   worst VMAX BMAX        exact worst window over all starts mod lcm(beta, V) (lcm <= 2e5), max of count - y s (D - N_P*)
import sys, random, itertools, math, time
from fractions import Fraction as F
from math import gcd
def lcm(a, b): return a // gcd(a, b) * b
def lcml(xs):
    r = 1
    for x in xs: r = lcm(r, x)
    return r
def lpd(b):                                 # largest proper divisor
    p = 2
    while p * p <= b:
        if b % p == 0: return b // p
        p += 1
    return 1
PATHS = []
for perm in itertools.permutations(range(4)):
    if perm[0] < perm[-1]: PATHS.append([(perm[i], perm[i + 1]) for i in range(3)])
assert len(PATHS) == 12
def antichain(V): return all(a % b and b % a for a, b in itertools.combinations(V, 2))
def cnt(a, M, d): return (a + M - 1) // d - (a - 1) // d       # multiples of d in [a, a + M - 1]
def overlap_exact(a, M, beta, V):
    tot = 0
    for r in range(1, 5):
        for T in itertools.combinations(V, r):
            tot += (-1) ** (r + 1) * cnt(a, M, lcml((beta,) + T))
    return tot
def overlap_direct(a, M, beta, V):
    first = -(-a // beta) * beta; tot = 0
    for x in range(first, a + M, beta):
        if any(x % v == 0 for v in V): tot += 1
    return tot
def consts(beta, V):
    s = lpd(beta); D = sum(F(1, v) for v in V)
    NP = [sum(F(1, lcm(V[i], V[j])) for i, j in P) for P in PATHS]
    N = sum(F(1, lcm(v, w)) for v, w in itertools.combinations(V, 2))
    return s, D, N, NP
def core(VMAX, BMAX):
    t0 = time.time(); ninst = 0; worst = None
    for V in itertools.combinations(range(2, VMAX + 1), 4):
        if not antichain(V): continue
        D = sum(F(1, v) for v in V)
        for beta in range(V[-1] + 1, BMAX + 1):
            s = lpd(beta); h = [gcd(beta, v) for v in V]
            for P in PATHS:
                lhs = sum(F(h[i], V[i]) for i in range(4)) - sum(F(lcm(h[i], h[j]), lcm(V[i], V[j])) for i, j in P)
                rhs = s * (D - sum(F(1, lcm(V[i], V[j])) for i, j in P))
                ninst += 1
                gap = lhs - rhs
                if worst is None or gap > worst[0]: worst = (gap, V, beta, P)
                if gap > 0: print('CORE VIOLATION', V, beta, P, lhs, rhs, flush=True); return
    print('core: every 4-antichain max <= %d, every beta in (max V, %d], all 12 paths: %d (V, beta, P) instances, '
          '0 violations; max (lhs - rhs) = %s at V=%s beta=%d; %.0f s' % (VMAX, BMAX, ninst, worst[0], worst[1], worst[2], time.time() - t0), flush=True)
def gen(rng, kind):
    """random (n, M, a, beta, V) instances."""
    n = rng.randint(10, 700)
    M = rng.randint(n * n // 2, 4 * n * n) if kind != 3 else rng.randint(n * n // 2, (11 * n * n) // 20)
    a = rng.randint(1, 10 ** 12)
    while True:
        if kind == 1:                                  # structured shapes times g
            sh = rng.choice([(6, 8, 9, 10), (4, 6, 9, 10), (12, 15, 18, 20), (6, 9, 10, 15), (6, 8, 9), (10, 12, 15, 18),
                             (2, 3, 5, 7), (6, 10, 15, 7), (4, 5, 6, 7)])
            if len(sh) == 3: sh = sh + (rng.randint(5, 40),)
            g = rng.randint(1, max(1, (2 * n - 1) // max(sh)))
            V = tuple(sorted(x * g for x in sh))
        else:
            V = tuple(sorted(rng.sample(range(max(2, n // 3), 2 * n), 4)))
        if len(set(V)) == 4 and antichain(V) and max(V) < 2 * n: break
    if kind == 2:                                      # beta sharing large factors with V
        L = lcm(rng.choice(V), rng.choice(V)); m = rng.randint(1, max(1, M // max(L, 2 * n) // 3) + 1)
        beta = L * m
        while beta < 2 * n: beta *= rng.randint(2, 5)
    else:
        beta = rng.randint(2 * n, max(2 * n, M // 2))
    return n, M, a, beta, V
def rand(N, seed):
    rng = random.Random(seed); t0 = time.time(); viol = 0; worst_a = worst_b = None; ndir = 0
    for it in range(N):
        n, M, a, beta, V = gen(rng, it % 4)
        if beta <= max(V): continue
        c = overlap_exact(a, M, beta, V)
        if M <= 400000 and it % 10 == 0:
            assert c == overlap_direct(a, M, beta, V); ndir += 1
        s, D, N_, NP = consts(beta, V); y = F(M, beta)
        for P, npv in zip(PATHS, NP):
            b = y * s * (D - npv) + 7
            if not c < b: viol += 1; print('VIOLATION (a)', n, M, a, beta, V, P, c, float(b), flush=True)
            g = c - b
            if worst_a is None or g > worst_a[0]: worst_a = (g, (n, M, a, beta, V, P))
        R = 2 * N_ / D; bb = (1 - R / 4) * s * y * D + 7
        assert max(NP) >= N_ / 2
        if not c < bb: viol += 1; print('VIOLATION (b)', n, M, a, beta, V, c, float(bb), flush=True)
        g = c - bb
        if worst_b is None or g > worst_b[0]: worst_b = (g, (n, M, a, beta, V))
    print('rand seed %d: %d instances (4 generators), (a) for all 12 paths and (b): %d violations; direct enumeration '
          'agreed on %d; max (count - bound): (a) %.4f at %s, (b) %.4f at %s; %.0f s'
          % (seed, N, viol, ndir, float(worst_a[0]), worst_a[1], float(worst_b[0]), worst_b[1], time.time() - t0), flush=True)
def worst(VMAX, BMAX, LMAX=200000):
    """over all starts a mod L (L = lcm(beta, V)): max count - y s (D - N_P*) with M = L*k + rem for a few M."""
    t0 = time.time(); best = None; ninst = 0
    for V in itertools.combinations(range(2, VMAX + 1), 4):
        if not antichain(V): continue
        for beta in range(V[-1] + 1, BMAX + 1):
            L = lcml((beta,) + V)
            if L > LMAX: continue
            s, D, N_, NP = consts(beta, V); npb = max(NP)
            # count of multiples of e in [a, a+M-1] for all a in [1, L]: use prefix structure; M in a few values
            for M in (beta * 3 + 1, L // 2 + 7, L - 1, L + beta // 2):
                if M <= 0: continue
                ninst += 1
                y = F(M, beta); base = y * s * (D - npb)
                # exact max over a of overlap: evaluate via indicator array over one period
                ind = [0] * (2 * L + M + 2)
                for x in range(beta, len(ind), beta):
                    if any(x % v == 0 for v in V): ind[x] = 1
                pre = [0]
                for v_ in ind: pre.append(pre[-1] + v_)
                mx = max(pre[a + M] - pre[a] for a in range(1, L + 1))
                g = mx - base
                if best is None or g > best[0]: best = (g, V, beta, M)
                if g >= 7: print('WORST-WINDOW VIOLATION', V, beta, M, mx, float(base), flush=True); return
    print('worst: 4-antichains max <= %d, beta in (max V, %d], lcm <= %d, 4 lengths M each: %d instances; max over all '
          'windows of count - y s (D - N_P*) = %s (%.4f) at V=%s beta=%d M=%d (< 7 required); %.0f s'
          % (VMAX, BMAX, LMAX, ninst, best[0], float(best[0]), best[1], best[2], best[3], time.time() - t0), flush=True)
if __name__ == '__main__':
    m = sys.argv[1]
    if m == 'core': core(int(sys.argv[2]), int(sys.argv[3]))
    elif m == 'rand': rand(int(sys.argv[2]), int(sys.argv[3]))
    elif m == 'worst': worst(int(sys.argv[2]), int(sys.argv[3]))
