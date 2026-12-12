# band050 (Claude builder, 2026-12-05): work list for the strip n^2/2 <= M < 0.55 n^2 (exact: 2M >= n^2 and 20M < 11n^2),
# n in [15, 596] (for n >= 597 the strip is closed by the c = 1/2 rows, JOURNAL Entries 280-281).  Modelled on
# band055/worklist055.py (read-only, not imported); imports read-only: pilot060/worklist060 (-> worklist070 = W, band070
# d3l_A / d3l_B), lower060/d3y.py, lower060/x6c.py, cntlow/cnt.py (LOC), hs4/hs4cert(_b).py, half/hs3g(_b).py,
# half/dqp_A.py and dqp_B.py (rows D2P, D3P; separate module copies per q), half/dqpuf.py (-> dqpu_A/B: D4P-VVu with
# k <= n+3) and half/d4puf.py (-> d4pu_A/B: S38's D4P-VVu with k <= n+1).  Output = what cert.c / cert2.c read:
# "n<TAB>M<TAB>mask", mask-0 lines dropped; bits 1 X6, 2 XV, 4 D1, 8 D2c, 16 D2n, 32 CNT (as cert.c).
# Closure of a bit at (n, M) <=> M >= thr(n); every row used is certified at M0 = thr and its certificate covers every
# M >= M0 (the rows' proved M-monotonicity); the threshold is the least certified pass found by bisection (bisection
# only affects conservativeness).  Each closing point below the S23 (map19) value is re-certified by checker B.
#   X6  : n >= 146: X6C at c = 1/2 (Entry 280 s.6.2: A every n of [60, 700], B every n of [146, 622]; applicability at
#         c = 1/2 re-derived in Entry 281) closes the strip;  n < 146: min(map19 X6 at c = 1/2 (S23 form, valid at every c),
#         least M with X6C at M0 = M (x6c checker A), re-certified by x6c checker B at the same T).
#   XV  : n >= 231: XV7 at c = 1/2 (xv6low A_sweep / B_all: A and B every n of [231, 1506], A and B certified failure
#         at 230) closes the strip;  n < 231: map19 XV6.
#   D1, D2c : worklist070.TESTS (S1 & D1L, Ch & D2cL at M0 = M; cmin 1/2 holds as M >= n^2/2), B re-check; or map19.
#   D2n : min of (a) map19 D2n5; (b) Regime IV (half note B.1): HS3G (H1 at M) & D2P (k <= n+3, pieces 1/20) at M0 = M;
#         B: hs3g_b and dqp_B (q = 2) at checker A's per-piece grid points (own search where needed);
#         (c) Regime I-III: HSL & D2nL at M0 = M, only for M >= 8n^2/15 (D2nL's cmin), B: worklist070.Bok.
#   CNT (|V| >= 3): min of two routes, each bisected separately, each closing point re-certified by checker B:
#     IV (Regime IV tree of the half note B.1 / Entry 276 s.2 / Entry 280 s.6.3; LOC3 at c = 1/2 holds for n >= 163
#         and every M >= n^2/2): n >= 163, K5''' (109M >= 25(2n-1)(n+33)), Ch, HS3G (H1) and HS4G3 (H2) at M, D2cL,
#         D2P, D3P (k <= n+3, pieces 1/20), D4P-VVu (k <= n+3, pieces 1/200, rho4 and u4 tables to s = 7.5) at M0 = M.
#     III (Regime III as worklist055's CNT, for M >= 8n^2/15 only): LOC (S27, cnt.loc_block at M exactly) instead of
#         n >= NLOC, D3 lemma 2M >= n(n+3), HSL, Ch, K5 (21M >= 5(2n-1)(n+31)), D2cL, D2nL, D3Y, and m' = 4:
#         K4 or (HS4G (S39) and S38's D4P-VVu (k <= n+1, pieces 1/200)).
# usage: worklist050.py out.tsv thr.tsv nlo nhi [routes]     routes: "IV,III" (default) or "IV"
import os, sys, time, importlib.util
from fractions import Fraction as F
sys.dont_write_bytecode = True
ROOT = '/path/to/erdos-708'; os.environ.setdefault('ERDOS708', ROOT)
HD = ROOT + '/src/hall_dec3'
sys.path.insert(0, HD + '/below_n0/pilot060')
import worklist060 as W60                    # -> worklist067 (D3Lv rows, B case1 dispatch) -> worklist070 (W)
W = W60.W; A, B = W.A, W.B
sys.path.insert(0, HD + '/lower060')
import d3y, x6c
sys.path.insert(0, HD + '/hs4')
import hs4cert as HA, hs4cert_b as HB
sys.path.insert(0, HD + '/half')
import hs3g as H3A, hs3g_b as H3B
import dqpuf, d4puf
RES = ROOT + '/results/hall_dec3'
RHO_T = RES + '/half/eve/vvs_q4_d200_s75.txt'; U_T = RES + '/half/vvu/vvu_q4_d200_s75.txt'
dqpuf.setup(200, RHO_T, U_T); d4puf.setup(200, RHO_T, U_T)
P4A, P4B = dqpuf.PA, dqpuf.PB                # D4P-VVu, k <= n+3
assert P4A.Q == 4 and P4A.KEX == 3 and P4B.KEX == 3

def _load(path, name):
    spec = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m); return m
CNTL = _load(HD + '/cntlow/cnt.py', 'cntlow_cnt')     # S27's LOC (loc_block); 'cnt' is taken by below_n0/cnt.py
assert hasattr(CNTL, 'loc_block')
QA, QB = {}, {}
for q in (2, 3):                             # separate module copies of dqp_A / dqp_B per q (pieces 1/20, S44 tables)
    a = _load(HD + '/half/dqp_A.py', 'dqpA%d' % q); a.setq(q); assert a.Q == q and a.H == F(1, 20) and a.KEX == 3
    b = _load(HD + '/half/dqp_B.py', 'dqpB%d' % q)
    b.Q = q; b.DM, b.UQ, b.EQ, b.CQ, b.KAP, b.K1, b.K0, b.TAB = b.PARS[q]
    b.YCAP = 1 / (1 - b.CQ / 2); b.CV = b.CQ * b.YCAP; b.RH = {}
    for ln in open(b.TAB):
        if ln[0] != '#': x, y = ln.split()[:2]; b.RH[F(x)] = F(y)
    b.SMAX = max(b.RH); assert b.H == F(1, 20) and b.KEX == 3
    QA[q], QB[q] = a, b

CLO, CHI = F(1, 2), F(11, 20); C815 = F(8, 15)
N_X6C, NXV7, NLOC3 = 146, 231, 163
KEYS = W.KEYS                                # X6 XV D1 D2c D2n CNT
SPF = None
def ceilF(x): return -((-x.numerator) // x.denominator)
def K4(n, M): return 71 * M >= 20 * (2 * n - 1) * (n + 15)
def K5(n, M): return 21 * M >= 5 * (2 * n - 1) * (n + 31)
def K5ppp(n, M): return 109 * M >= 25 * (2 * n - 1) * (n + 33)
used = {}
def hsA(n, M):                               # (H1), (H2) at M0 = M (c = M/n^2, ceil(c n^2) = M)
    M_, h1, h2, _, _ = H3A.check(n, F(M, n * n), SPF); assert M_ == M; return h1, h2
def hsB(n, M): return H3B.ok(n, F(M, n * n))
def dqp_ok(q, n, M):
    a = QA[q]; ok, u = a.check_n(F(M, n * n), n)
    if ok: used[('D%dP' % q, n, M)] = u
    return ok
def dqp_Brecheck(b, c, n, usedA):
    """checker B piece by piece at checker A's grid point; a piece A called empty but B not, or whose A point B cannot
    certify, falls back to B's own search (piece_pass).  True = certified PASS (as half/d4puf.B_recheck)."""
    ga = dict(usedA); row = b.Row(c, n)
    for pc in row.pcs:
        if pc['empty']: continue
        g = ga.get(pc['j'])
        if isinstance(g, tuple) and row.case1(pc, g[0]) and row.case2(pc, g[0], g[1]): continue
        if row.piece_pass(pc) is None: return False
    return True
def d4u_ok(n, M):
    ok, u = P4A.check_n(F(M, n * n), n)
    if ok: used[('D4PU', n, M)] = u
    return ok
def d4u3_ok(n, M):
    ok, u = d4puf.PA.check_n(F(M, n * n), n)
    if ok: used[('D4PU3', n, M)] = u
    return ok
def D3Y_ok(n, M):
    A.setrow('D3Y'); c = F(M, n * n)
    for TL in d3y.fl_cands(c, n, maxc=4):
        if d3y.checkA(c, n, n, *TL)[0]: used[('D3Y', n, M)] = TL; return True
    return False
def setB_D3Y():
    B.RN = 'D3Y'; (B.Q, B.DM, B.UQ, B.EQ, B.KEX, B.CV, B.KAP, B.VVT, B.YCAP, B.KC, B.YMQ) = B.ROWS['D3Y']
def LOC(n, M): return CNTL.loc_block(F(M, n * n), n, n)[0]
def HS4G_A(n, M): return not HA.check_n(n, F(M, n * n), SPF)[1]
def HS4G_B(n, M):
    M_, ok = HB.ok(n, F(M, n * n)); assert M_ == M; return ok

# ---- route IV
def CNT4(n, M):
    if n < NLOC3 or not (K5ppp(n, M) and W.Ch(n, M)): return False
    h1, h2 = hsA(n, M)
    return (h1 and h2 and W.row_ok('D2cL', n, M) and dqp_ok(2, n, M) and dqp_ok(3, n, M) and d4u_ok(n, M))
def CNT4_B(n, m):
    c = F(m, n * n); h1, h2 = hsB(n, m)
    return (h1 and h2 and W.Bok('D2cL', n, m) and dqp_Brecheck(QB[2], c, n, used[('D2P', n, m)])
            and dqp_Brecheck(QB[3], c, n, used[('D3P', n, m)]) and dqp_Brecheck(P4B, c, n, used[('D4PU', n, m)]))
# ---- route III (M >= 8n^2/15)
def m4_3(n, M): return K4(n, M) or (HS4G_A(n, M) and d4u3_ok(n, M))
def CNT3(n, M):
    return (W.D3lem(n, M) and W.HSL(n, M) and W.Ch(n, M) and K5(n, M) and LOC(n, M) and W.row_ok('D2cL', n, M)
            and W.row_ok('D2nL', n, M) and D3Y_ok(n, M) and m4_3(n, M))
def CNT3_B(n, m):
    ok = W.Bok('D2cL', n, m) and W.Bok('D2nL', n, m)
    setB_D3Y(); T, lam = used[('D3Y', n, m)]
    ok = ok and d3y.checkB(F(m, n * n), n, T, lam)
    tag = 'K4'
    if ok and not K4(n, m):
        tag = 'D4PU3'; ok = HS4G_B(n, m) and d4puf.B_recheck(F(m, n * n), n, used[('D4PU3', n, m)])
    return ok, tag
# ---- D2n
def D2n4(n, M): return hsA(n, M)[0] and dqp_ok(2, n, M)
def D2n4_B(n, m): return hsB(n, m)[0] and dqp_Brecheck(QB[2], F(m, n * n), n, used[('D2P', n, m)])
def D2n3(n, M): return W.HSL(n, M) and W.row_ok('D2nL', n, M)
X6T = {}
def X6C_ok(n, M):
    T = x6c.leastT(n, M)
    if T is None: return False
    X6T[(n, M)] = T; return True
def bis(test, lo, hi):
    """least M in [lo, hi] with test(M) (tested at hi first), or hi + 1."""
    if lo > hi or not test(hi): return hi + 1
    if test(lo): return lo
    a, b = lo, hi
    while b - a > 1:
        m = (a + b) // 2
        if test(m): b = m
        else: a = m
    return b

ROUTES = ['IV', 'III']
def work(n):
    t0 = time.time(); W._used.clear(); used.clear(); X6T.clear()
    Mlo = ceilF(CLO * n * n); Mhi = ceilF(CHI * n * n) - 1; M815 = max(Mlo, ceilF(C815 * n * n))
    assert 2 * Mlo >= n * n and 2 * (Mlo - 1) < n * n and 20 * Mhi < 11 * n * n and 20 * (Mhi + 1) >= 11 * n * n
    mp = W.map19.row((CLO, n, 'real'))['thr']
    th, src, bchk = {}, {}, []
    # X6
    if n >= N_X6C: th['X6'] = Mlo; src['X6'] = 'X6C'
    else:
        th['X6'] = mp['X6']; src['X6'] = 'S23'
        m = bis(lambda M: X6C_ok(n, M), Mlo, min(Mhi, th['X6'] - 1))
        if m <= Mhi and m < th['X6']:
            okB = x6c.checkB(n, m, X6T[(n, m)]); bchk.append('X6C@%d(T=%s):%s' % (m, X6T[(n, m)], 'ok' if okB else 'FAIL'))
            if okB: th['X6'] = m; src['X6'] = 'X6C'
    th['XV'] = Mlo if n >= NXV7 else mp['XV6']; src['XV'] = 'XV7' if n >= NXV7 else 'S23'
    # D1, D2c (worklist070's tests)
    old = {'D1': mp['D1'], 'D2c': mp['D2c']}
    for k in ('D1', 'D2c'):
        f, rows = W.TESTS[k]; th[k] = old[k]; src[k] = 'S23'
        m = bis(lambda M: f(n, M), Mlo, min(Mhi, old[k] - 1))
        if m <= Mhi and m < old[k]:
            okB = all(W.Bok(r, n, m) for r in rows); bchk.append('%s@%d:%s' % (k, m, 'ok' if okB else 'FAIL'))
            if okB: th[k] = m; src[k] = 'S30'
    # D2n
    th['D2n'] = mp['D2n5']; src['D2n'] = 'S23'
    m = bis(lambda M: D2n4(n, M), Mlo, min(Mhi, th['D2n'] - 1))
    if m <= Mhi and m < th['D2n']:
        okB = D2n4_B(n, m); bchk.append('D2n@%d(D2P):%s' % (m, 'ok' if okB else 'FAIL'))
        if okB: th['D2n'] = m; src['D2n'] = 'D2P'
    if 'III' in ROUTES:
        m = bis(lambda M: D2n3(n, M), M815, min(Mhi, th['D2n'] - 1))
        if m <= Mhi and m < th['D2n']:
            okB = W.Bok('D2nL', n, m); bchk.append('D2n@%d(D2nL):%s' % (m, 'ok' if okB else 'FAIL'))
            if okB: th['D2n'] = m; src['D2n'] = 'D2nL'
    # CNT
    th['CNT'] = Mhi + 1; src['CNT'] = 'open'
    m = bis(lambda M: CNT4(n, M), Mlo, Mhi)
    if m <= Mhi:
        okB = CNT4_B(n, m); bchk.append('CNT@%d(IV):%s' % (m, 'ok' if okB else 'FAIL'))
        if okB: th['CNT'] = m; src['CNT'] = 'IV'
    if 'III' in ROUTES:
        m = bis(lambda M: CNT3(n, M), M815, min(Mhi, th['CNT'] - 1))
        if m <= Mhi and m < th['CNT']:
            okB, tag = CNT3_B(n, m); bchk.append('CNT@%d(III,%s):%s' % (m, tag, 'ok' if okB else 'FAIL'))
            if okB: th['CNT'] = m; src['CNT'] = 'III'
    for k in KEYS:
        if th[k] > Mhi: src[k] = 'open'
    r = 2 * n - 2; ps = W.gscore.primes_upto(r)
    L = W.gsfast.LPF[Mlo:Mhi + 1]; O = W.gsfast.OM[Mlo:Mhi + 1]; Ms = W.np.arange(Mlo, Mhi + 1)
    feas = [int(M) for M in Ms[(L <= r) & (O >= 3)] if W.gscore.is_gs(int(M), int(M), r, ps)]
    out = []
    for M in feas:
        mask = sum(1 << i for i, k in enumerate(KEYS) if M < th[k])
        if mask: out.append((M, mask))
    info = '%d\t%d\t%d\t%d\t%d\t%s\t%s\t%s\t%.1f' % (n, Mlo, Mhi, len(feas), len(out),
           ' '.join(str(min(th[k], Mhi + 1)) for k in KEYS), ','.join('%s:%s' % (k, src[k]) for k in KEYS),
           ';'.join(bchk) or '-', time.time() - t0)
    return n, out, info

if __name__ == '__main__':
    outf, thrf, nlo, nhi = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
    if len(sys.argv) > 5: ROUTES = sys.argv[5].split(',')
    W.gsfast.tables(ceilF(CHI * nhi * nhi) + 10)
    SPF = HA.spf_table(ceilF(CHI * nhi * nhi) + 10)
    with open(outf, 'w') as f, open(thrf, 'w') as g:
        g.write('# band 050: 1/2 n^2 <= M < 11/20 n^2; X6C from %d, XV7 from %d; CNT routes %s (IV: LOC3 n >= %d, K5ppp, Ch, '
                'HS3G/HS4G3, D2cL, D2P, D3P, D4P-VVu k<=n+3; III (M >= 8n^2/15): LOC, D3lem, HSL, Ch, K5, D2cL, D2nL, D3Y, '
                'K4 | HS4G & D4P-VVu k<=n+1).  n Mlo Mhi feasible listed  thresholds (least closed M, Mhi+1 = open) %s  '
                'source  B-recheck  sec\n' % (N_X6C, NXV7, ','.join(ROUTES), NLOC3, ' '.join(KEYS)))
        for n in range(nlo, nhi + 1):
            n_, out, info = work(n)
            for M, mask in out:
                assert 2 * M >= n * n and 20 * M < 11 * n * n and 0 < mask < 64
                f.write('%d\t%d\t%d\n' % (n, M, mask))
            f.flush(); g.write(info + '\n'); g.flush()
