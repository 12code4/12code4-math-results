# hall18 second checker for the counting rows: per-n, exact Fractions, written from notes.md section 3 (not from m3blk.py).
# Differences from m3blk.py: no block/worst-corner reduction (each n is checked at M = ceil(c n^2)), the p-loop is
# linear over every p = 0..l (no binary search, so no use of the monotonicity in k), every bound is computed as a
# Fraction in its displayed form (F(K,A,X) as a quotient; bins by powers of A/(A-1)).
# usage: ref_m3.py c Acs K0 n0 Nt nsample  -> checks n0-1 (must fail), n0..n0+30, nsample spread points in (n0+30, Nt]
import sys, math, random
from fractions import Fraction as F
AMAX = 40
def nbins(ratio, A, sq=False):
    B = 0; r = F(A, A - 1) ** (2 if sq else 1); x = F(1)
    while x < ratio: x *= r; B += 1
    return B
def Fcs(M, X, K, A):      # Lemma CS-bin lower bound: |U| > F
    return (F(M * K, X) - K) ** 2 / (F(M * K, X) + K * K + F(2 * M * (K * K // 4), (A - 1) * X))
def IA(MoverX, KK, A):    # Lemma I_A: max over 2 <= j <= KK of (M/X) c_j - j(j+1)/2
    best = None
    for j in range(2, KK + 1):
        v = MoverX * (j - F(j * (j - 1), 2 * A)) - F(j * (j + 1), 2)
        best = v if best is None else max(best, v)
    return best
def ceil_div(a, b): return -(-a // b)
def check(n, c, Acs, K0):
    M = math.ceil(c * n * n); N = n; z = math.isqrt(M)
    Ba = {A: nbins(F(4) / c, A) for A in range(2, AMAX + 1)}
    m1 = Ba[Acs] * (K0 - 1) + 1
    why = []
    if not M * M >= 2 * N * (2 * N - 1) ** 2: why.append('S1')
    if not M ** 3 >= (2 * N) ** 3 * (2 * N - 1) ** 2: why.append('Ch')
    if not M * M >= 32 * N * (2 * N - 1) ** 2: why.append('P2')
    if not (3 * M >= 2 * N * (N + 1) and 21 * M >= 16 * N * (N + 6)): why.append('l01')
    if not (2 * N - 1 < M and Fcs(M, 2 * N - 1, K0, Acs) > 2 * N - 1): why.append('mbig')
    if why: return why
    def free(l, m, k):
        if 2 * M >= (k - 1) * (k + 2): return True
        if l >= 3 and k * k <= 3 * M and 21 * M >= 8 * k * (k + 5): return True
        for A in range(2, AMAX + 1):
            Bl = nbins(F(k * k, M), A); Kl = ceil_div(l, Bl) if Bl else l
            if Kl >= 2 and min(A, Kl) >= 2 and IA(F(M, k), min(A, Kl), A) > k - 1: return True
            if Kl >= 2 and M > k - 1 and Fcs(M, k - 1, Kl, A) > k - 1: return True
            Ka = ceil_div(m, Ba[A]) if Ba[A] else m
            if Ka >= 2 and min(A, Ka) >= 2 and IA(F(M, 2 * N), min(A, Ka), A) > k - 1: return True
            if Ka >= 2 and M > 2 * N - 1 and Fcs(M, 2 * N - 1, Ka, A) > k - 1: return True
        return False
    def pok(p, k):
        if 4 * M >= (k + 2) ** 2: return True
        for A in range(2, AMAX + 1):
            Bp = nbins(F(k * k, M), A, sq=True); Kp = ceil_div(p, Bp) if Bp else p
            if Kp >= 2 and z > 1 and Fcs(z, 1, Kp, A) > k - 1: return True
            if Kp >= 2 and min(A, Kp) >= 2 and IA(F(z), min(A, Kp), A) > k - 1: return True
        return False
    for l in range(2, m1):
        m = max(l, 3)
        for p in range(0, l + 1):
            k = min(2 * N, N + p * l - p * (p - 1) // 2)
            if free(l, m, k): continue
            if p >= 2 and pok(p, k): continue
            return [('m3', m, l, p, k)]
    return []
if __name__ == "__main__":
    c = F(sys.argv[1]); Acs, K0, n0, Nt, ns = map(int, sys.argv[2:7])
    random.seed(18)
    r = check(n0 - 1, c, Acs, K0)
    print('c=%s Acs=%d K0=%d: n0-1=%d fails: %s %s' % (c, Acs, K0, n0 - 1, bool(r), r), flush=True)
    pts = list(range(n0, n0 + 31)) + sorted(random.sample(range(n0 + 31, Nt + 1), min(ns, Nt - n0 - 30))) + [Nt]
    bad = [(x, check(x, c, Acs, K0)) for x in pts]
    bad = [b for b in bad if b[1]]
    print('   checked %d values of n in [%d, %d] (n0..n0+30, %d random, N_t): failures %s' % (len(pts), n0, Nt, ns, bad or 'none'), flush=True)
