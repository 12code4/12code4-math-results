# cntlow second checker, written from the note (sections 2-5), not from cnt.py.  Differences from cnt.py:
#  - per n and per k: no n-blocks, no k-blocks (each k in [n+2, 2n] separately, M = ceil(c n^2));
#  - LOC partitions are fixed geometric bins from the top (ratios RATIOS, best total taken), no dynamic programming;
#    bin bounds CS(K), BF(K) evaluated as Fractions in their displayed form;
#  - kappa (Lemma K3) from a brute force over ALL integer triples v1 < v2 < v3 <= 121 (every shape with two of
#    b12, b13, b23 below 12 has a primitive representative with v3 <= 121, note section 4), E by inclusion-exclusion
#    over the 7 subsets, compared with the analytic bound 397/144 for the other shapes.
# usage: ref_cnt.py c n_lo n_hi [step]  -> checks every n (or every step-th n) of [n_lo, n_hi]; prints failures per condition
import sys, math, time
from fractions import Fraction as Fr
RATIOS = [Fr(51, 50), Fr(26, 25), Fr(53, 50), Fr(11, 10), Fr(23, 20), Fr(6, 5), Fr(13, 10)]
def lcm(a, b): return a // math.gcd(a, b) * b
# ---------------------------------------------------------------- kappa by brute force
def build_triples(V3=121):
    vals = []
    for v3 in range(3, V3 + 1):
        for v2 in range(2, v3):
            l23 = lcm(v2, v3)
            for v1 in range(1, v2):
                l12 = lcm(v1, v2); l13 = lcm(v1, v3); l123 = lcm(l12, v3)
                E = Fr(1, v1) + Fr(1, v2) + Fr(1, v3) - Fr(1, l12) - Fr(1, l13) - Fr(1, l23) + Fr(1, l123)
                vals.append((v3 * E, Fr(v3, v2), Fr(v3, v1)))
    vals.sort(key=lambda t: t[0])
    return vals
LARGE = 1 + Fr(11, 12) + Fr(11, 12) ** 2
TRIPLES = None
def kappa_ref(rho1, rho2):
    for val, r32, r31 in TRIPLES:
        if val >= LARGE: return LARGE
        if r32 <= rho2 and r31 <= rho1: return val
    return LARGE
# ---------------------------------------------------------------- bins (Lemma CB as displayed)
def bound_K(M, x, X, K):
    t = Fr(-(-M // X) - 1); q = K * K // 4; h = Fr(X - x - 1, x + 1)
    cs = (K * t) ** 2 / (K * t + K * (K - 1) + 2 * t * q * h)
    bf = K * t - Fr(K * (K - 1), 2) - t * q * h
    return max(cs, bf)
def cap(M, x, X, kk):
    if X - x <= 1: return X - x
    if -(-M // X) - 1 < 1: return X - x
    for K in range(2, min(X - x, 200) + 1):
        if bound_K(M, x, X, K) >= kk: return K - 1
    return X - x
def capsum_geo(M, a, b, kk):
    if b <= a: return 0
    best = None
    for r in RATIOS:
        tot = 0; X = b
        while X > a:
            x = max(a, int(Fr(X) / r))
            if x >= X: x = X - 1
            tot += cap(M, x, X, kk); X = x
            if best is not None and tot >= best: break
        if best is None or tot < best: best = tot
    return best
def loc_n(c, n):
    M = -((-c.numerator * n * n) // c.denominator); worst = None
    for k in range(n + 2, 2 * n + 1):
        a = (2 * M) // (k + 2)
        if a >= k - 1: continue                       # 2M >= (k-1)(k+2): no value above the least one below k
        N1 = capsum_geo(M, a, k - 1, k - 1)
        b2 = -(-(k + 2) // 2) - 1
        N2 = capsum_geo(M, a, b2, k - 1) if b2 > a else 0
        D = 1 + N1 + N2 * (N2 + 1) // 2
        sl = (k - n - 1) - D
        if worst is None or sl < worst[0]: worst = (sl, k, N1, N2)
        if sl < 0: return False, worst
    return True, worst
def tri_n(c, n):
    M = -((-c.numerator * n * n) // c.denominator)
    kap = kappa_ref(Fr((2 * n - 1) * (n + 1), M), Fr((2 * n - 1) * (n + 3), 2 * M))
    new = kap * M >= (n + 7) * (2 * n - 1)
    old = 3 * M >= 2 * n * (n + 1) and 21 * M >= 16 * n * (n + 6)
    return new or old, kap
def cheap_n(c, n):
    M = -((-c.numerator * n * n) // c.denominator)
    return {'S1': M * M >= 2 * n * (2 * n - 1) ** 2, 'Ch': M ** 3 >= 8 * n ** 3 * (2 * n - 1) ** 2,
            'P2': M * M >= 32 * n * (2 * n - 1) ** 2}
if __name__ == "__main__":
    c = Fr(sys.argv[1]); lo, hi = int(sys.argv[2]), int(sys.argv[3]); step = int(sys.argv[4]) if len(sys.argv) > 4 else 1
    t0 = time.time(); TRIPLES = build_triples()
    print('kappa table: %d triples (v3 <= 121), %.1f s; least values %s' % (len(TRIPLES), time.time() - t0,
          [(str(v), str(a), str(b)) for v, a, b in TRIPLES[:2]]), flush=True)
    fails = {}; t0 = time.time(); cnt = 0; worst = None
    for n in list(range(lo, hi + 1, step)) + ([hi] if (hi - lo) % step else []):
        cnt += 1
        for nm, v in cheap_n(c, n).items():
            if not v: fails.setdefault(nm, []).append(n)
        ok, kap = tri_n(c, n)
        if not ok: fails.setdefault('TRI', []).append(n)
        ok, w = loc_n(c, n)
        if not ok: fails.setdefault('LOC', []).append(n)
        elif w and (worst is None or w[0] < worst[1][0]): worst = (n, w)
    short = {k: (v if len(v) <= 6 else v[:3] + ['...'] + v[-3:]) for k, v in fails.items()}
    print('c=%s n in [%d, %d] step %d (%d values): failures %s; least LOC slack (n, (slack, k, N1, N2)) %s; %.1f s'
          % (c, lo, hi, step, cnt, short or 'none', worst, time.time() - t0), flush=True)
