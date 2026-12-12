# d4l: S30's Prop D_qL with q = 4 (row D4L: m' = |V_min| = 4, k <= n+1, the m' = 4 branch of Theorem 12's Prop L1'),
# with the sharp V-V constant c_4 = 6/7 of Lemma VV* (S33).  Note: notes/d4l-claude-2026-12-04.md.
# Imports band070's checker A (d3l_A.py) and checker B (d3l_B.py) read-only and unchanged, and adds two rows:
#   D4L   : q = 4, (delta_min, u, e) = (8/35, 16, 15)       Lemma F(i), F(iv) with m = 4 (Theorem 11), as Theorem 12 D4
#           k_max = n + 1 (kex = 1)                          S30 split (2M >= n(n+3)) + Theorem 12 L1'
#           k_lo = (71/20) y_o - 14                          Lemma K4 window form |U_V cap I| > (71/20) M/(2n-1) - 15
#           y_m = 4 y_o                                      every small value is <= 2n - 1
#           vvt = c_4 = 6/7                                  tau-branch V-V coefficient (C1Q step 1/5), Lemma VV*
#           ycap = 1/(1 - c_4/2) = 7/4, kap = 9              y_V < (7/4)(k + 9): |U_V cap I| > (4/7) y_V - 10
#           cV = c_4 * ycap = 3/2                            m0-branch V-V term c_V (k + kappa) xi^2
#           cmin = 4 c_4 / (2q - 1) = 24/49                  C1Q step 5 / step 8 shortcut condition
#   D4Lk3 : the same with k_max = n + 3 (kex = 3), for the c <= 1/2 tree (LOC_3, S32 s. 2.3); not used for c > 1/2.
# Checker B hard-codes cmin by q inside Row.case1 ({3: 16/25, 2: 8/15, 1: 0}); the wrapper replaces that method by a
# copy whose only change is cmin = 24/49.
# usage: d4l.py ROW sweep c lo hi | ROW fail c n | ROW Bpass c n T lam | ROW Bfail c n | ROW Bsample c lo hi count seed T lam
import sys, os
sys.dont_write_bytecode = True
sys.path.insert(0, '/path/to/erdos-708/src/hall_dec3/band070')
from fractions import Fraction as F
C4 = F(6, 7); YCAP = 1 / (1 - C4 / 2); CV = C4 * YCAP; CMIN = 4 * C4 / 7
assert (YCAP, CV, CMIN) == (F(7, 4), F(3, 2), F(24, 49))
assert F(1, 2) * F(2, 3) * F(4, 5) * F(6, 7) == F(8, 35)          # Lemma F(i), m = 4
assert (2 ** 4 - 1, 2 ** 4) == (15, 16)                          # Lemma F(iv), m = 4: e = 8 + 7, u = 15 + 1
assert 4 * 5 // 2 - 1 == 9                                       # kappa = q(q+1)/2 - 1
ROWNAME = sys.argv[1] if len(sys.argv) > 1 and sys.argv[1] in ('D4L', 'D4Lk3') else os.environ.get('ROW', 'D4L')
KEX = {'D4L': 1, 'D4Lk3': 3}[ROWNAME]
import d3l_A as A
A.ROWS[ROWNAME] = dict(q=4, dl=F(8, 35), u=16, e=15, kex=KEX, cV=CV, kap=9, vvt=C4, ycap=YCAP, kc=(F(71, 20), 14), cmin=CMIN)
A.setrow(ROWNAME)
import d3l_B as B
B.ROWS[ROWNAME] = (4, F(8, 35), 16, 15, KEX, CV, 9, C4, YCAP, (F(71, 20), 14), 4)
B.RN = ROWNAME; B.Q, B.DM, B.UQ, B.EQ, B.KEX, B.CV, B.KAP, B.VVT, B.YCAP, B.KC, B.YMQ = B.ROWS[ROWNAME]
iv, q, lo, hi = B.iv, B.q, B.lo, B.hi

def case1_v(s, T, cert=False):          # = d3l_B.Row.case1 with cmin = 24/49
    side = hi(s.m0) <= lo(s.d) and hi(s.A) <= 2 and s.c >= CMIN
    if not cert and not side: return False
    X = 1 / q(T)
    for t in (s.tau, s.m0):
        for k in (s.klo, s.kmax):
            if cert:
                for i in range(1, 65):
                    x = iv.mpf(lo(X)) * i / 64
                    if lo(k * s.Phi(t, x / k, k)) >= 1: return True
                continue
            stack = [(iv.mpf(0), iv.mpf(hi(X)))]; cnt = 0
            while stack:
                a, b = stack.pop(); cnt += 1
                if cnt > 20000: return False
                x = iv.mpf([lo(a), hi(b)])
                if hi(k * s.Phi(t, x / k, k)) < 1: continue
                m = (a + b) / 2; m = iv.mpf(lo(m))
                if lo(k * s.Phi(t, m / k, k)) >= 1: return False
                stack += [(a, m), (m, b)]
    return False if cert else True
B.Row.case1 = case1_v

if __name__ == '__main__':
    import time, random
    args = sys.argv[2:] if sys.argv[1] in ('D4L', 'D4Lk3') else sys.argv[1:]
    mode = args[0]; c = F(args[1]); t0 = time.time(); RN = ROWNAME
    if c < CMIN: print('%s c=%s: hypothesis fails (needs c >= 24/49)' % (RN, c)); sys.exit(0)
    if mode == 'sweep':
        lo_, hi_ = int(args[2]), int(args[3])
        lf, nb, used, dt = A.sweep(c, lo_, hi_)
        print('%s checker A  c=%s  n in [%d, %d]: last failing n = %s (row holds on [%s, %d]); blocks %d; %.0f s'
              % (RN, c, lo_, hi_, lf, (lf + 1) if lf else lo_, hi_, nb, dt), flush=True)
        print('  grid points used (T, lam): n-count  ' + ', '.join('(%s, %s): %d' % (a, b, k) for (a, b), k in sorted(used.items())))
    elif mode == 'fail':
        n = int(args[2]); bad = A.certify_fail(c, n)
        print('%s checker A  c=%s  n=%d: %d grid points, not certified failing: %s; %.0f s'
              % (RN, c, n, len(A.TG) * len(A.LAMS), bad if bad else 'none -> certified FAIL at every grid point', time.time() - t0))
    elif mode == 'Bpass':
        n, T, lam = int(args[2]), F(args[3]), F(args[4])
        print('%s checker B  c=%s n=%d (T, lam)=(%s, %s): %s; %.1f s' % (RN, c, n, T, lam,
              'certified PASS' if B.check(c, n, T, lam) else 'not certified', time.time() - t0))
    elif mode == 'Bfail':
        n = int(args[2]); r = B.Row(c, n); bad = []
        for T in B.TG:
            if r.case1(T, cert=True): continue
            for lam in B.LAMS:
                if not r.case2(T, lam, cert=True): bad.append((str(T), str(lam)))
        print('%s checker B  c=%s n=%d: grid points not certified failing: %s; %.0f s'
              % (RN, c, n, bad or 'none -> certified FAIL at every grid point', time.time() - t0))
    elif mode == 'Bsample':
        lo_, hi_, cnt, seed = int(args[2]), int(args[3]), int(args[4]), int(args[5])
        TL = (F(args[6]), F(args[7]))
        rnd = random.Random(seed); ns = sorted(set([lo_, hi_] + [int(lo_ * (hi_ / lo_) ** rnd.random()) for _ in range(cnt)]))
        bad = []; alt = 0
        for n in ns:
            if B.check(c, n, *TL): continue
            if any(B.check(c, n, *x) for x in A.fl_cands(c, n)): alt += 1
            else: bad.append(n)
        print('%s checker B  c=%s: %d values of n in [%d, %d] (log-uniform, seed %d) at (T, lam)=(%s, %s) (other grid points for %d n): not certified %s; %.0f s'
              % (RN, c, len(ns), lo_, hi_, seed, TL[0], TL[1], alt, bad or 'none', time.time() - t0))
