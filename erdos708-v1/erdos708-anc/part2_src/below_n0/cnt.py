# hall19: the m >= 3 counting row of Theorem 10 (hall18 notes section 3) evaluated EXACTLY at one integer pair (n, M).
# Same conditions as the lab's m3blk.py / ref_m3.py, with M the given integer, N = n, and the bins of (tau, 2n)
# taken with the exact ratio 2n/tau = 4n^2/M (m3blk uses 4/c >= 4n^2/M).  The lab's bins / cs / ia helpers are
# imported unchanged.  (Acs, K0) for the "mbig" option (m >= m1) is searched: for each Acs the least K0 with
# F(K0, Acs, 2n-1) > 2n-1, keeping the smallest m1.
# Conditions: l01 (Triple'' for l <= 1), mbig, and for 2 <= l < m1, 0 <= p <= l, k_p = min(2n, n + p l - p(p-1)/2):
# a free option or (p >= 2) a p-option.  Props S1/Ch/P2 are NOT part of this row (they belong to D1/D2c/D2n).
import math
from common import ROOT
import m3blk as B                      # lab module (thm15), on sys.path via common
AMAX = B.AMAX
def config(n, M, kmax_K0=60):
    best = None
    for A in range(2, AMAX + 1):
        Ba = B.bins(4 * n * n, M, A)
        for K0 in range(2, kmax_K0 + 1):
            if B.cs(M, 2 * n - 1, K0, A, 2 * n):
                m1 = Ba * (K0 - 1) + 1
                if best is None or m1 < best[0]: best = (m1, A, K0, Ba)
                break
    return best
class Cnt:
    def __init__(s, n, M):
        s.N = n; s.M = M; s.s = math.isqrt(M)
        s.Ba = {A: B.bins(4 * n * n, M, A) for A in range(2, AMAX + 1)}
    free = B.Blk.free
    pok = B.Blk.pok
    def run(s):
        M, N = s.M, s.N
        if not (3 * M >= 2 * N * (N + 1) and 21 * M >= 16 * N * (N + 6)): return ('l01',)
        cf = config(N, M)
        if cf is None: return ('mbig',)
        s.m1 = cf[0]
        for l in range(2, s.m1):
            m = max(l, 3)
            kp = lambda p: min(2 * N, N + p * l - p * (p - 1) // 2)
            if s.free(l, m, kp(l)): continue
            lo, hi = -1, l
            while hi - lo > 1:
                mid = (lo + hi) // 2
                if s.free(l, m, kp(mid)): lo = mid
                else: hi = mid
            for p in range(hi, l + 1):
                if p < 2: return ('m3', m, l, p)
                if not s.pok(p, kp(p)): return ('m3', m, l, p, kp(p))
        return None
def ok(n, M):
    r = Cnt(n, M).run()
    return r is None, r
