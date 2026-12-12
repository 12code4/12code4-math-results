# hall18: counting rows of Theorem 10 (small values only) with Lemma CS-bin and the D-split (notes.md, section 3).
# Exact integers.  A block [n1, n2] is certified if every condition holds at the worst corner:
#   M = ceil(c n1^2) (smallest M of the block; every bound is increasing in M), N = n2 (largest n; every bound is
#   decreasing in n through 2n, tau-bins use the ratio 4/c >= 4n^2/M), k at its largest value (every bound is
#   decreasing in k).  A block of length 1 is the exact check at M = ceil(c n^2).
# Conditions:
#   S1, Ch, P2 (Hall for small values alone), l01 (Triple'' when l <= 1), mbig (m >= m1: CS-bin on bins of (tau, 2n)),
#   and for 2 <= l < m1, 0 <= p <= l, k_p = min(2N, N + p l - p(p-1)/2), m = max(l, 3):
#   free options (pair, triple, IA-low, IA-all, CS-low, CS-all) or, if p >= 2, p-options (pair-p, CS-p, IA-p).
# usage: m3blk.py c Acs K0 lo hi [bmax]  -> scan [lo, hi] with adaptive blocks; prints last failure and timing.
import sys, math, time
from fractions import Fraction as F
AMAX = 40
def bins(num, den, A, sq=False):
    # least B >= 0 with (A/(A-1))^B >= num/den (sq: (A/(A-1))^(2B) >= num/den)
    if num <= den: return 0
    B = max(0, int(math.log(num / den) / ((2 if sq else 1) * math.log(A / (A - 1)))) - 1)
    e = 2 if sq else 1
    while A ** (e * B) * den < num * (A - 1) ** (e * B): B += 1
    return B
def cs(M, X, K, A, k):
    # Lemma CS-bin: K values <= X of one bin of ratio A/(A-1): |U| > F; returns F > k - 1 (needs M > X, K >= 2)
    if K < 2 or M <= X: return False
    q = K * K // 4
    return (A - 1) * K * K * (M - X) ** 2 > (k - 1) * X * ((A - 1) * M * K + (A - 1) * K * K * X + 2 * M * q)
def ia(Mnum, Mden, KK, A, k):
    # Lemma I_A with 1/v_j >= Mden/(...) : (Mnum/Mden) c_j - j(j+1)/2 > k - 1 for some 2 <= j <= KK
    for j in range(2, KK + 1):
        if Mnum * (2 * A * j - j * (j - 1)) - A * Mden * j * (j + 1) > 2 * A * Mden * (k - 1): return True
    return False
class Blk:
    def __init__(s, c, Acs, K0, n1, n2):
        s.c = c; s.N = n2; s.M = -((-c.numerator * n1 * n1) // c.denominator); s.s = math.isqrt(s.M)
        s.Acs, s.K0 = Acs, K0
        s.Ba = {A: bins(4 * c.denominator, c.numerator, A) for A in range(2, AMAX + 1)}
        s.m1 = s.Ba[Acs] * (K0 - 1) + 1
    def cheap(s):
        M, N = s.M, s.N; d = {}
        d['S1'] = M * M >= 2 * N * (2 * N - 1) ** 2
        d['Ch'] = M ** 3 >= (2 * N) ** 3 * (2 * N - 1) ** 2
        d['P2'] = M * M >= 32 * N * (2 * N - 1) ** 2
        d['l01'] = 3 * M >= 2 * N * (N + 1) and 21 * M >= 16 * N * (N + 6)
        d['mbig'] = cs(M, 2 * N - 1, s.K0, s.Acs, 2 * N)
        return d
    def free(s, l, m, k):
        M, N = s.M, s.N
        if 2 * M >= (k - 1) * (k + 2): return 'pair'
        if l >= 3 and k * k <= 3 * M and 21 * M >= 8 * k * (k + 5): return 'triple'
        for A in range(2, AMAX + 1):
            Bl = bins(k * k, M, A); Kl = -(-l // Bl) if Bl > 0 else l
            if ia(M, k, min(A, Kl), A, k): return 'IA-low'
            if cs(M, k - 1, Kl, A, k): return 'CS-low'
            Ka = -(-m // s.Ba[A]) if s.Ba[A] > 0 else m
            if ia(M, 2 * N, min(A, Ka), A, k): return 'IA-all'
            if cs(M, 2 * N - 1, Ka, A, k): return 'CS-all'
        return None
    def pok(s, p, k):
        M, z = s.M, s.s
        if 4 * M >= (k + 2) ** 2: return 'pair-p'
        for A in range(2, AMAX + 1):
            Bp = bins(k * k, M, A, sq=True); Kp = -(-p // Bp) if Bp > 0 else p
            if cs(z, 1, Kp, A, k): return 'CS-p'
            if ia(z, 1, min(A, Kp), A, k): return 'IA-p'
        return None
    def m3(s, trace=None):
        N = s.N
        for l in range(2, s.m1):
            m = max(l, 3)
            kp = lambda p: min(2 * N, N + p * l - p * (p - 1) // 2)
            r = s.free(l, m, kp(l))
            if r:
                if trace is not None: trace[r] = trace.get(r, 0) + 1
                continue
            lo, hi = -1, l                       # free(kp(lo)) true or lo=-1 ; free(kp(hi)) false
            while hi - lo > 1:
                mid = (lo + hi) // 2
                if s.free(l, m, kp(mid)): lo = mid
                else: hi = mid
            for p in range(hi, l + 1):
                if p < 2: return (m, l, p, None)
                r = s.pok(p, kp(p))
                if not r: return (m, l, p, kp(p))
                if trace is not None: trace[r] = trace.get(r, 0) + 1
        return None
    def ok(s):
        d = s.cheap()
        if not all(d.values()): return False, [x for x, v in d.items() if not v]
        r = s.m3()
        return r is None, r
def scan(c, Acs, K0, lo, hi, bmax=256):
    n = lo; b = 1; last = None; nblk = 0
    while n <= hi:
        n2 = min(n + b - 1, hi); good, why = Blk(c, Acs, K0, n, n2).ok(); nblk += 1
        if good: n = n2 + 1; b = min(2 * b, bmax)
        elif b == 1: last = (n, why); n += 1
        else: b = max(1, b // 4)
    return last, nblk
if __name__ == "__main__":
    c = F(sys.argv[1]); Acs = int(sys.argv[2]); K0 = int(sys.argv[3]); lo, hi = int(sys.argv[4]), int(sys.argv[5])
    bmax = int(sys.argv[6]) if len(sys.argv) > 6 else 256
    t = time.time(); last, nblk = scan(c, Acs, K0, lo, hi, bmax)
    b = Blk(c, Acs, K0, lo, lo)
    print('c', c, 'Acs', Acs, 'K0', K0, 'm1', b.m1, '| scan', lo, hi, '| last failure', last,
          '| blocks', nblk, '| %.0f s' % (time.time() - t), flush=True)
