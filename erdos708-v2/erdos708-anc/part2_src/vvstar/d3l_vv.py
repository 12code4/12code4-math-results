# vvstar: S30's row D3L with the sharp V-V constant c_3 = 20/31 of Lemma VV* (note: notes/vvstar-claude-2026-12-04.md, s. 5).
# Imports band070's checker A (d3l_A.py) and checker B (d3l_B.py) read-only and unchanged, and adds one row 'D3Lv':
#   q = 3, (delta_min, u, e) = (4/15, 8, 7), k_max = n + 1, k_lo = (8/3) y_o - 6     (as D3L)
#   vvt = c_3 = 20/31                       (tau-branch V-V coefficient, C1Q step 1/5)
#   ycap = 1/(1 - c_3/2) = 31/21, kap = 5   (cap: y_V < (31/21)(k + 5), Lemma VV* consequence)
#   cV = c_3 * ycap = 20/21                 (m0-branch V-V term c_V (k + kappa) xi^2)
#   cmin = 4 c_3 / (2q - 1) = 16/31         (C1Q step 5 / step 8 shortcut condition)
# Checker B hard-codes cmin = 16/25 for q = 3 inside Row.case1; the wrapper replaces that method by a copy whose only
# change is cmin = 16/31 (the condition of C1Q step 5 with c_3 = 20/31).
# usage: d3l_vv.py sweep c lo hi | fail c n | Bpass c n T lam | Bfail c n | Bsample c lo hi count seed T lam
import sys, os
sys.dont_write_bytecode = True
sys.path.insert(0, '/path/to/erdos-708/src/hall_dec3/band070')
from fractions import Fraction as F
C3 = F(20, 31); YCAP = 1 / (1 - C3 / 2); CV = C3 * YCAP; CMIN = 4 * C3 / 5
assert (YCAP, CV, CMIN) == (F(31, 21), F(20, 21), F(16, 31))
import d3l_A as A
A.ROWS['D3Lv'] = dict(q=3, dl=F(4, 15), u=8, e=7, kex=1, cV=CV, kap=5, vvt=C3, ycap=YCAP, kc=(F(8, 3), 6), cmin=CMIN)
A.setrow('D3Lv')
import d3l_B as B
B.ROWS['D3Lv'] = (3, F(4, 15), 8, 7, 1, CV, 5, C3, YCAP, (F(8, 3), 6), 3)
B.RN = 'D3Lv'; B.Q, B.DM, B.UQ, B.EQ, B.KEX, B.CV, B.KAP, B.VVT, B.YCAP, B.KC, B.YMQ = B.ROWS['D3Lv']
iv, q, lo, hi = B.iv, B.q, B.lo, B.hi

def case1_v(s, T, cert=False):          # = d3l_B.Row.case1 with cmin = 16/31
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
    mode = sys.argv[1]; c = F(sys.argv[2]); t0 = time.time()
    if c < CMIN: print('D3Lv c=%s: hypothesis fails (needs c >= 16/31)' % c); sys.exit(0)
    if mode == 'sweep':
        lo_, hi_ = int(sys.argv[3]), int(sys.argv[4])
        lf, nb, used, dt = A.sweep(c, lo_, hi_)
        print('D3Lv checker A  c=%s  n in [%d, %d]: last failing n = %s (row holds on [%s, %d]); blocks %d; %.0f s'
              % (c, lo_, hi_, lf, (lf + 1) if lf else lo_, hi_, nb, dt), flush=True)
        print('  grid points used (T, lam): n-count  ' + ', '.join('(%s, %s): %d' % (a, b, k) for (a, b), k in sorted(used.items())))
    elif mode == 'fail':
        n = int(sys.argv[3]); bad = A.certify_fail(c, n)
        print('D3Lv checker A  c=%s  n=%d: %d grid points, not certified failing: %s; %.0f s'
              % (c, n, len(A.TG) * len(A.LAMS), bad if bad else 'none -> certified FAIL at every grid point', time.time() - t0))
    elif mode == 'Bpass':
        n, T, lam = int(sys.argv[3]), F(sys.argv[4]), F(sys.argv[5])
        print('D3Lv checker B  c=%s n=%d (T, lam)=(%s, %s): %s; %.1f s' % (c, n, T, lam,
              'certified PASS' if B.check(c, n, T, lam) else 'not certified', time.time() - t0))
    elif mode == 'Bfail':
        n = int(sys.argv[3]); r = B.Row(c, n); bad = []
        for T in B.TG:
            if r.case1(T, cert=True): continue
            for lam in B.LAMS:
                if not r.case2(T, lam, cert=True): bad.append((str(T), str(lam)))
        print('D3Lv checker B  c=%s n=%d: grid points not certified failing: %s; %.0f s'
              % (c, n, bad or 'none -> certified FAIL at every grid point', time.time() - t0))
    elif mode == 'Bsample':
        lo_, hi_, cnt, seed = int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
        TL = (F(sys.argv[7]), F(sys.argv[8]))
        rnd = random.Random(seed); ns = sorted(set([lo_, hi_] + [int(lo_ * (hi_ / lo_) ** rnd.random()) for _ in range(cnt)]))
        bad = []; alt = 0
        for n in ns:
            if B.check(c, n, *TL): continue
            if any(B.check(c, n, *x) for x in A.fl_cands(c, n)): alt += 1
            else: bad.append(n)
        print('D3Lv checker B  c=%s: %d values of n in [%d, %d] (log-uniform, seed %d) at (T, lam)=(%s, %s) (other grid points for %d n): not certified %s; %.0f s'
              % (c, len(ns), lo_, hi_, seed, TL[0], TL[1], alt, bad or 'none', time.time() - t0))
