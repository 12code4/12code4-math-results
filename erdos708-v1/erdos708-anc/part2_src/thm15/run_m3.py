# hall18: counting rows: block scan from LO to the tail point N_t plus the analytic tail (notes.md, section 3.4).
# Tail (n >= N_t, M >= c n^2), all exact:
#  (i)  p <= 1 (D <= l <= m1 - 1): pair option 2cn^2 >= (n + m1 - 2)(n + m1 + 1); quadratic, positive leading
#       coefficient 2c - 1, holds at N_t and N_t is past its vertex.
#  (ii) p >= 2 (D <= Dmax = m1(m1-1)/2): pair-p 4cn^2 >= (n + Dmax + 2)^2; same.
#  (iii) S1, Ch, P2: c^2 n^3 / (2 (2n-1)^2) etc. increasing in n; l01 linear; mbig: F/z increasing in z and
#        z = M/(2n-1) >= c n/2, so F > (F/z)(z0) c n/2 >= 2n - 1 once (F/z)(z0) c/4 >= 1, z0 = c N_t/2.
# usage: run_m3.py c Acs K0 LO
import sys, math, time
from fractions import Fraction as F
from m3blk import Blk, scan
def quad_tail(a, b, c0):
    # least integer n >= vertex with a n^2 + b n + c0 >= 0 (a > 0)
    n = max(1, math.ceil(F(-b, 2 * a) if b < 0 else 1))
    while a * n * n + b * n + c0 < 0: n += 1
    return n
def tail(c, Acs, K0, m1):
    d1 = m1 - 1; D = m1 * (m1 - 1) // 2
    # (i) 2c n^2 - (n + d1 - 1)(n + d1 + 2) >= 0  <=>  (2c-1) n^2 - (2 d1 + 1) n - (d1-1)(d1+2) >= 0
    t1 = quad_tail(2 * c - 1, -(2 * d1 + 1), -(d1 - 1) * (d1 + 2))
    # (ii) 4c n^2 - (n + D + 2)^2 >= 0  <=>  (4c-1) n^2 - 2(D+2) n - (D+2)^2 >= 0
    t2 = quad_tail(4 * c - 1, -2 * (D + 2), -(D + 2) ** 2)
    Nt = max(t1, t2)
    # (iii) at Nt with M = c Nt^2 (real lower bound), monotone forms
    n = Nt; M = c * n * n
    ok3 = (M * M >= 2 * n * (2 * n - 1) ** 2 and M ** 3 >= (2 * n) ** 3 * (2 * n - 1) ** 2 and M * M >= 32 * n * (2 * n - 1) ** 2
           and 3 * c * n >= 2 * (n + 1) and 21 * c * n >= 16 * (n + 6) and 3 * c > 2 and 21 * c > 16)
    z0 = c * n / 2; K = K0; A = Acs; q = K * K // 4; beta = F(2 * q, A - 1)
    Fz = K * K * (z0 - 1) ** 2 / ((K + beta) * z0 * z0 + K * K * z0)      # (F/z)(z0)
    ok_mbig = Fz * c / 4 >= 1
    return Nt, t1, t2, ok3, ok_mbig
if __name__ == "__main__":
    c = F(sys.argv[1]); Acs = int(sys.argv[2]); K0 = int(sys.argv[3]); LO = int(sys.argv[4])
    m1 = Blk(c, Acs, K0, LO, LO).m1
    Nt, t1, t2, ok3, okm = tail(c, Acs, K0, m1)
    t = time.time(); last, nblk = scan(c, Acs, K0, LO, Nt)
    print('c=%s Acs=%d K0=%d m1=%d | tail N_t=%d (p<=1: %d, p>=2: %d) cheap-monotone ok at N_t: %s, mbig tail ok: %s'
          % (c, Acs, K0, m1, Nt, t1, t2, ok3, okm))
    print('   block scan [%d, %d]: last failure %s, %d blocks, %.1f s  ->  counting row n0 = %s'
          % (LO, Nt, last, nblk, time.time() - t, (last[0] + 1) if last else '<=%d' % LO), flush=True)
