# Work list for the band 0.55 n^2 <= M < 0.6 n^2 (exact: 20M >= 11n^2 and 5M < 3n^2) below its certified band start
# (notes/band055-claude-2026-12-04.md).  Modelled on pilot060/worklist060.py and lower060/recount060.py; imports them
# (and through them pilot067/worklist067.py, pilot070/worklist070.py), lower060/d3y.py, lower060/x6c.py,
# band055/d4pf.py (S38's d4low/d4p_A.py, d4p_B.py with pieces of width 1/200) and hs4/hs4cert.py, hs4cert_b.py, all
# read-only.  Output format = what cert.c reads: "n<TAB>M<TAB>mask", mask-0 lines dropped; bits as in cert.c:
#   1 X6 (V empty), 2 XV (V={v}, v^2>M), 4 D1 (V={v}, v^2<=M), 8 D2c (V={v,w}, v|w), 16 D2n (antichain pair),
#   32 CNT (|V| >= 3).
# Closure of a bit at (n, M) <=> M >= thr(n); every row used is monotone in M (each row's certificate at M0 covers every
# M >= M0), so the least certified M found by bisection starts a closed up-set; each threshold is a certified pass.
#   X6  : n >= N_X6C = 122: X6C (S40) at M0 = (11/20) n^2 (checker A every n in [122, 526], S23 X6 above 500; checker B
#         sample, rows055/X6C_055.txt) closes the whole band;  n < 122: min(map19 X6 at c = 11/20 (S23 form),
#         least M with X6C at M0 = M (x6c checker A), re-certified by x6c checker B at the same T).
#   XV  : n >= NXV7 = 187: XV7 (S29) at c = 11/20 (S36 rows/xv7_sweep.txt: A every n in [187, 2200]; checker B new6b.py
#         every n in [187, 517], certified fail at 186: rows055/xv7B_055.txt) closes the whole band; else map19 XV6.
#   D1 / D2c / D2n : worklist070.work verbatim: S1 & D1L, Ch & D2cL, HSL & D2nL at M0 = M (checker A, cmin 1/2, 1/2,
#         8/15 asserted by A), closing points re-certified by checker B; or map19 (S23 forms).
#   CNT (|V| >= 3, any k): S30 split, as S32 Regime III / S36 s.1.1 (c in (1/2, 40/71] and above):
#         k >= n+2: Prop LOC, n >= NLOC = 122 (S36 rows/cnt_loc.txt: last failure 121 at 11/20; locwide on
#               [4000, 66331]; S27 tail 66331), monotone in M;
#         k <= n+1: 2M >= n(n+3) (Lemma D3 -> D <= 1), then
#               m' = 1, 2: Ch & D2cL, HSL & D2nL;   m' = 3: HSL & D3Y (S40; d3y checker A at M0 = M);
#               m' = 4: K4 (71M >= 20(2n-1)(n+15)) or [HS4G (S39, exact, at M) and D4P (S38 row, pieces of width
#                       1/200, VVs table vvs_q4_d200.txt; d4p checker A at M0 = M)];
#               m' >= 5: K5 (21M >= 5(2n-1)(n+31)).
#         Closing point re-certified by checker B: D2cL / D2nL (worklist070.Bok), D3Y (d3y.checkB at A's (T, lam)),
#         and, when K4 fails there, HS4G (hs4cert_b) and D4P (d4p_B at A's per-piece (T, lam), own search otherwise).
#         A failed B recheck leaves the bit open on the whole band for that n.
# usage: worklist055.py out.tsv thr.tsv nlo nhi
import os, sys, time
from fractions import Fraction as F
sys.dont_write_bytecode = True
ROOT = '/path/to/erdos-708'; os.environ.setdefault('ERDOS708', ROOT)
sys.path.insert(0, ROOT + '/src/hall_dec3/below_n0/pilot060')
import worklist060 as W60                    # -> worklist067 (D3Lv rows, B case1 dispatch) -> worklist070 (W)
W = W60.W; A, B = W.A, W.B
sys.path.insert(0, ROOT + '/src/hall_dec3/lower060')
import d3y, x6c
sys.path.insert(0, ROOT + '/src/hall_dec3/band055')
import d4pf
sys.path.insert(0, ROOT + '/src/hall_dec3/hs4')
import hs4cert as HA, hs4cert_b as HB
D4P_D = 200
D4P_TAB = ROOT + '/results/hall_dec3/band055/vvs_q4_d200.txt'
d4pf.setup(D4P_D, D4P_TAB)
CLO, CHI = F(11, 20), F(3, 5)
NXV7, NLOC, N_X6C = 187, 122, 122
W.CLO, W.CHI, W.NXV7 = CLO, CHI, NXV7
KEYS = W.KEYS                                # X6 XV D1 D2c D2n CNT
SPF = None
def K4(n, M): return 71 * M >= 20 * (2 * n - 1) * (n + 15)
def K5(n, M): return 21 * M >= 5 * (2 * n - 1) * (n + 31)
def HS4G_A(n, M): return not HA.check_n(n, F(M, n * n), SPF)[1]          # check_n uses ceil(c n^2) = M
def HS4G_B(n, M):
    M_, ok = HB.ok(n, F(M, n * n)); assert M_ == M; return ok
used = {}
def D3Y_ok(n, M):
    A.setrow('D3Y'); c = F(M, n * n)
    for TL in d3y.fl_cands(c, n, maxc=4):
        if d3y.checkA(c, n, n, *TL)[0]: used[('D3Y', n, M)] = TL; return True
    return False
def D4P_ok(n, M):
    ok, u = d4pf.PA.check_n(F(M, n * n), n)
    if ok: used[('D4P', n, M)] = u
    return ok
def m4(n, M):                                # m' = 4 closed (k <= n+1)
    return K4(n, M) or (HS4G_A(n, M) and D4P_ok(n, M))
def CNT(n, M):
    return (n >= NLOC and W.D3lem(n, M) and W.HSL(n, M) and W.Ch(n, M) and K5(n, M)
            and W.row_ok('D2cL', n, M) and W.row_ok('D2nL', n, M) and D3Y_ok(n, M) and m4(n, M))
def setB_D3Y():
    B.RN = 'D3Y'; (B.Q, B.DM, B.UQ, B.EQ, B.KEX, B.CV, B.KAP, B.VVT, B.YCAP, B.KC, B.YMQ) = B.ROWS['D3Y']
def CNT_B(n, m):
    ok = W.Bok('D2cL', n, m) and W.Bok('D2nL', n, m)
    setB_D3Y(); T, lam = used[('D3Y', n, m)]
    ok = ok and d3y.checkB(F(m, n * n), n, T, lam)
    tag = 'K4'
    if not K4(n, m):
        tag = 'D4P'
        ok = ok and HS4G_B(n, m) and d4pf.B_recheck(F(m, n * n), n, used[('D4P', n, m)])
    return ok, tag
X6T = {}
def X6C_ok(n, M):
    T = x6c.leastT(n, M)
    if T is None: return False
    X6T[(n, M)] = T; return True

def work(n):
    t0 = time.time(); W._used.clear(); used.clear(); X6T.clear()
    Mlo = W.ceilF(CLO * n * n); Mhi = W.ceilF(CHI * n * n) - 1
    assert 20 * Mlo >= 11 * n * n and 20 * (Mlo - 1) < 11 * n * n and 5 * Mhi < 3 * n * n and 5 * (Mhi + 1) >= 3 * n * n
    mp = W.map19.row((CLO, n, 'real'))['thr']
    th, src, bchk = {}, {}, []
    # X6
    if n >= N_X6C: th['X6'] = Mlo; src['X6'] = 'X6C'
    else:
        m = W.bis(lambda M: X6C_ok(n, M), Mlo, Mhi); th['X6'] = mp['X6']; src['X6'] = 'S23'
        if m <= Mhi and m < mp['X6']:
            okB = x6c.checkB(n, m, X6T[(n, m)]); bchk.append('X6C@%d(T=%s):%s' % (m, X6T[(n, m)], 'ok' if okB else 'FAIL'))
            if okB: th['X6'] = m; src['X6'] = 'X6C'
    th['XV'] = Mlo if n >= NXV7 else mp['XV6']; src['XV'] = 'XV7' if n >= NXV7 else 'S23'
    # D1, D2c, D2n: worklist070.work's logic verbatim
    old = {'D1': mp['D1'], 'D2c': mp['D2c'], 'D2n': mp['D2n5']}
    for k in ('D1', 'D2c', 'D2n'):
        f, rows = W.TESTS[k]
        m = W.bis(lambda M: f(n, M), Mlo, Mhi)
        if m < old[k] and m <= Mhi:
            okB = all(W.Bok(r, n, m) for r in rows)
            bchk.append('%s@%d:%s' % (k, m, 'ok' if okB else 'FAIL'))
            if not okB: m = old[k]
        if m < old[k]: th[k] = m; src[k] = 'S30'
        else: th[k] = old[k]; src[k] = 'S23'
    # CNT
    m = W.bis(lambda M: CNT(n, M), Mlo, Mhi); th['CNT'] = Mhi + 1; src['CNT'] = 'open'
    if m <= Mhi:
        okB, tag = CNT_B(n, m)
        bchk.append('CNT@%d(%s,D3Y%s):%s' % (m, tag, used[('D3Y', n, m)], 'ok' if okB else 'FAIL'))
        if okB: th['CNT'] = m; src['CNT'] = tag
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
    W.gsfast.tables(W.ceilF(CHI * nhi * nhi) + 10)
    SPF = HA.spf_table(4 * nhi + 10)
    with open(outf, 'w') as f, open(thrf, 'w') as g:
        g.write('# band 055: 11/20 n^2 <= M < 3/5 n^2, NXV7 %d, LOC from n = %d, X6C from n = %d, CNT with D3Y, K4 | HS4G & '
                'D4P(1/%d), K5.  n Mlo Mhi feasible listed  thresholds (least closed M, Mhi+1 = open) %s  source  '
                'B-recheck  sec\n' % (NXV7, NLOC, N_X6C, D4P_D, ' '.join(KEYS)))
        for n in range(nlo, nhi + 1):
            n_, out, info = work(n)
            for M, mask in out:
                assert 20 * M >= 11 * n * n and 5 * M < 3 * n * n and 0 < mask < 64
                f.write('%d\t%d\t%d\n' % (n, M, mask))
            f.flush(); g.write(info + '\n'); g.flush()
