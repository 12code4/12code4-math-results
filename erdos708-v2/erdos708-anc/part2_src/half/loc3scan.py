# half: LOC_3 on n-blocks (note section 5).  For n in [n1, n2] and every M >= c n1^2 (S27 sec. 5 monotonicity):
#  (a) every k in [n1+4, 2 n2] with (k-1)(k+2) > 2M has dbound(M, k2) <= max(k - n2 - 1, 3) on k-blocks [k, k2]
#      (the least k - n - 1 over n in [n1, min(n2, k-4)]), so no violator with m >= 3 has k >= n + 4;
#  (b) dbound(M, n2 + 3) <= 3, so D, D_A <= 3 for every violator with k <= n + 3 (dbound covers all k <= k2).
# dbound = S27's cntlow/cnt.py (Lemma L2 + D3 + CB), imported read-only.  usage: loc3scan.py c lo hi W
import sys, time
sys.dont_write_bytecode = True
sys.path.insert(0, '/path/to/erdos-708/src/hall_dec3/cntlow')
from fractions import Fraction as F
import cnt
def loc3_block(c, n1, n2, g=1.01):
    M = -((-c.numerator * n1 * n1) // c.denominator)
    DA, _ = cnt.dbound(M, n2 + 3, g)
    if DA > 3: return False, ('DA', DA)
    k = n1 + 4; kb = 1
    while k <= 2 * n2:
        if 2 * M >= (k - 1) * (k + 2): k += 1; continue
        k2 = min(2 * n2, k + kb - 1)
        D, info = cnt.dbound(M, k2, g)
        need = max(k - n2 - 1, 3)
        if D > need:
            if kb > 1: kb = max(1, kb // 4); continue
            return False, ('k', k, D, need)
        k = k2 + 1; kb = min(2 * kb, 64) if need - D > 2 else kb
    return True, None
if __name__ == '__main__':
    c = F(sys.argv[1]); lo, hi, W = int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]); t0 = time.time()
    n = lo; nb = 0; bad = []
    while n <= hi:
        st = [(n, min(hi, n + max(1, n // W) - 1))]; nxt = st[0][1] + 1
        while st:
            a, b = st.pop(); nb += 1; ok, why = loc3_block(c, a, b)
            if ok: continue
            if a == b: bad.append((a, why)); continue
            m = (a + b) // 2; st += [(m + 1, b), (a, m)]
        n = nxt
    print('LOC_3 n-blocks c=%s n in [%d, %d] (width <= n/%d): failing n %s; blocks %d; %.0f s'
          % (c, lo, hi, W, bad[:10] if bad else 'none', nb, time.time() - t0), flush=True)
