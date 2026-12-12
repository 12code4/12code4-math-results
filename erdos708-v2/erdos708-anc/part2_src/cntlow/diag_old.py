# cntlow: diagnosis of the S23 counting scan at its last failure (task item 1).  Recomputes, with exact Fractions and the
# formulas of the S23 note section 3 (as implemented in thm15/ref_m3.py), the best value of every option at the failing
# configuration (m, l, p, k) and its slack value - (k - 1).  An option "holds" when its lower bound for |U_V| is >= k - 1
# (the S23 scan tests value > k - 1, strictly; slack 0 counts as a failure there).  Also prints, for each p = 0..l, which options hold, to show where the scan stops.
# usage: diag_old.py c n Acs K0
import sys, math
from fractions import Fraction as F
AMAX = 40
def nbins(ratio, A, sq=False):
    B = 0; r = F(A, A - 1) ** (2 if sq else 1); x = F(1)
    while x < ratio: x *= r; B += 1
    return B
def Fcs(M, X, K, A):
    return (F(M * K, X) - K) ** 2 / (F(M * K, X) + K * K + F(2 * M * (K * K // 4), (A - 1) * X))
def IA(MoverX, KK, A):
    best = None
    for j in range(2, KK + 1):
        v = MoverX * (j - F(j * (j - 1), 2 * A)) - F(j * (j + 1), 2)
        best = v if best is None else max(best, v)
    return best
def cdiv(a, b): return -(-a // b)
def options(n, c, l, m, p, k):
    M = math.ceil(c * n * n); N = n; z = math.isqrt(M); out = {}
    out['pair  2M/(k-1) - 3 + ... (2M >= (k-1)(k+2))'] = F(2 * M, k - 1) - 3
    if l >= 3 and k * k <= 3 * M: out['triple 21M/(8k) - 6'] = F(21 * M, 8 * k) - 6
    best = {}
    for A in range(2, AMAX + 1):
        Bl = nbins(F(k * k, M), A); Kl = cdiv(l, Bl) if Bl else l
        Ba = nbins(F(4) / c, A); Ka = cdiv(m, Ba) if Ba else m
        cand = {}
        if Kl >= 2: cand['IA-low'] = IA(F(M, k), min(A, Kl), A); cand['CS-low'] = Fcs(M, k - 1, Kl, A)
        if Ka >= 2: cand['IA-all'] = IA(F(M, 2 * N), min(A, Ka), A); cand['CS-all'] = Fcs(M, 2 * N - 1, Ka, A)
        if p >= 2:
            Bp = nbins(F(k * k, M), A, sq=True); Kp = cdiv(p, Bp) if Bp else p
            if Kp >= 2: cand['CS-p'] = Fcs(z, 1, Kp, A); cand['IA-p'] = IA(F(z), min(A, Kp), A)
        for nm, v in cand.items():
            if v is not None and (nm not in best or v > best[nm][0]): best[nm] = (v, A)
    for nm, (v, A) in best.items(): out['%s (best A=%d)' % (nm, A)] = v
    if p >= 2: out['pair-p 2M/floor(sqrt M) - 3'] = F(2 * M, z) - 3
    return M, out
if __name__ == "__main__":
    c = F(sys.argv[1]); n = int(sys.argv[2]); Acs, K0 = int(sys.argv[3]), int(sys.argv[4])
    M = math.ceil(c * n * n)
    Ba = nbins(F(4) / c, Acs); m1 = Ba * (K0 - 1) + 1
    print('c=%s n=%d M=%d sqrt(M)=%.1f m1=%d' % (c, n, M, M ** 0.5, m1))
    print('mbig: F(K0=%d, A=%d, 2n-1) = %.2f vs 2n-1 = %d' % (K0, Acs, float(Fcs(M, 2 * n - 1, K0, Acs)), 2 * n - 1))
    first = None
    for l in range(2, m1):
        m = max(l, 3)
        for p in range(0, l + 1):
            k = min(2 * n, n + p * l - p * (p - 1) // 2)
            M_, out = options(n, c, l, m, p, k)
            if max(out.values()) <= k - 1:          # the S23 scan needs value > k - 1 (strict)
                first = (l, m, p, k, out); break
        if first: break
    if first:
        l, m, p, k, out = first
        print('first failing configuration in scan order: l=%d m=%d p=%d k=%d (k-1=%d)' % (l, m, p, k, k - 1))
        for nm, v in sorted(out.items(), key=lambda kv: -kv[1]):
            print('   %-45s %10.2f   slack %+9.2f' % (nm, float(v), float(v - (k - 1))))
    else:
        print('no failing configuration (only the cheap conditions can fail)')
