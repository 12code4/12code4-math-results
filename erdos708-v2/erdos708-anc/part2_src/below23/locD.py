# below23: LOC with an allowance D* ("LOC_D*").  For c <= 1/2 the S27 split (k <= n+1 => D <= 1; k >= n+2 => LOC) breaks:
# 2M < n(n+3) and LOC fails near k = n+2.  Here, for one (n, M = ceil(c n^2)), we compute with S27's own D-bound
# (cntlow/cnt.py dbound = Lemma L2 + Lemma D3 + Lemma CB, imported read-only, unchanged):
#   Dstar(n) = max{ k - n : n+2 <= k <= 2n, (k-1)(k+2) > 2M, dbound(M, k) > k - n - 1 }   (1 if the set is empty)
# so every violator with m >= 3 has k <= n + Dstar (count (D): k <= n + D <= n + dbound), and
#   DA(n) = dbound(M, n + Dstar)  bounds D and D_A(V) for every such violator.
# Monotone in M (S27 section 5), so M = ceil(c n^2) covers all M >= c n^2 at this n.  Per n only (no n-blocks).
# usage: locD.py c n1,n2,...
import sys, time
sys.dont_write_bytecode = True
sys.path.insert(0, '/path/to/erdos-708/src/hall_dec3/cntlow')
from fractions import Fraction as F
import cnt
def locD(c, n, g=1.01):
    M = -((-c.numerator * n * n) // c.denominator)
    k = n + 2; kb = 1; dstar = 1
    while k <= 2 * n:
        if 2 * M >= (k - 1) * (k + 2): k += 1; continue
        k2 = min(2 * n, k + kb - 1)
        D, info = cnt.dbound(M, k2, g)
        if D > k - n - 1:
            if kb > 1: kb = max(1, kb // 4); continue
            dstar = k - n; k += 1; continue
        k = k2 + 1; kb = min(2 * kb, 64)
    DA, info = cnt.dbound(M, n + dstar, g)
    return dstar, DA, info[:3]
if __name__ == '__main__':
    c = F(sys.argv[1])
    for n in map(int, sys.argv[2].split(',')):
        t0 = time.time(); ds, DA, inf = locD(c, n)
        print('c=%s n=%d: Dstar=%d (m>=3 violators have k <= n+%d), D and D_A <= %d at k = n+Dstar (a, N1, N2 = %s); %.1fs'
              % (c, n, ds, ds, DA, inf, time.time() - t0), flush=True)
