# lower060: recount of the band-065 work list (0.65 n^2 <= M < 2/3 n^2, n <= 379); a copy of recount060.py with the band switched with the new rows of this note:
#   CNT : worklist060's test with D3Lv replaced by D3Y (d3y.py checker A at M0 = M; closing point re-certified by d3y's
#         checker B, and D2cL / D2nL by worklist070.Bok, at the same grid point);  all other conjuncts unchanged
#         (n >= NLOC = 105, Lemma D3, HSL, Ch, K4, K5, D2cL, D2nL).
#   X6  : X6C (x6c.py) holds at M0 = (13/20) n^2 for every n >= N_X6C (results/hall_dec3/lower060/X6C_065.txt), hence for
#         every M in the band (X6C at M0 covers [M0, n^2)); below N_X6C the S23 threshold of thr060.tsv is kept.
#   other bits (XV, D1, D2c, D2n): unchanged (thr065.tsv).
# A listed point of work060.tsv (read-only) stays open iff some bit of its mask is not closed by the new thresholds.
# Imports worklist060 / worklist067 / worklist070 and d3y read-only; nothing committed is modified.
# usage: recount060.py N_X6C out_thr.tsv out_open.tsv out_summary.txt [nlo nhi]
import os, sys, time
from fractions import Fraction as F
sys.dont_write_bytecode = True
ROOT = '/path/to/erdos-708'
sys.path.insert(0, ROOT + '/src/hall_dec3/below_n0/pilot060')
import worklist060 as W60
W = W60.W; A, B = W.A, W.B
W60.setband('065')
sys.path.insert(0, ROOT + '/src/hall_dec3/lower060')
import d3y
WORK = '/path/to/runs/pilot060/work065.tsv'
THR = ROOT + '/results/hall_dec3/below_n0/pilot060/thr065.tsv'
NLOC = W60.BANDS['065'][3]
used = {}
def setB_D3Y():
    B.RN = 'D3Y'; (B.Q, B.DM, B.UQ, B.EQ, B.KEX, B.CV, B.KAP, B.VVT, B.YCAP, B.KC, B.YMQ) = B.ROWS['D3Y']
def D3Y_ok(n, M):
    A.setrow('D3Y'); c = F(M, n * n)
    for TL in d3y.fl_cands(c, n, maxc=4):
        if d3y.checkA(c, n, n, *TL)[0]: used[(n, M)] = TL; return True
    return False
def CNT(n, M):
    return (n >= NLOC and W.D3lem(n, M) and W.HSL(n, M) and W.Ch(n, M) and W.K4(n, M) and W60.K5(n, M)
            and W.row_ok('D2cL', n, M) and W.row_ok('D2nL', n, M) and D3Y_ok(n, M))
def main():
    nx6c = int(sys.argv[1]); fthr, fopen, fsum = sys.argv[2:5]
    nlo, nhi = (int(sys.argv[5]), int(sys.argv[6])) if len(sys.argv) > 6 else (15, 379)
    old = {}
    for line in open(THR):
        if line.startswith('#'): continue
        t = line.split('\t'); old[int(t[0])] = (int(t[1]), int(t[2]), [int(x) for x in t[5].split()])
    new = {}; t0 = time.time()
    with open(fthr, 'w') as g:
        g.write('# n Mlo Mhi  old X6 CNT  new X6 CNT  CNT-source  B-recheck  sec\n')
        for n in range(nlo, nhi + 1):
            t1 = time.time(); W._used.clear(); used.clear()
            Mlo, Mhi, th = old[n]; x6o, cnto = th[0], th[5]
            x6n = Mlo if n >= nx6c else x6o
            m = W.bis(lambda M: CNT(n, M), Mlo, Mhi); src = 'open'; bchk = '-'
            if m <= Mhi and m < cnto:
                setB_D3Y(); T, lam = used[(n, m)]
                okB = W.Bok('D2cL', n, m) and W.Bok('D2nL', n, m)
                setB_D3Y(); okB = okB and d3y.checkB(F(m, n * n), n, T, lam)
                bchk = 'CNT@%d(%s,%s):%s' % (m, T, lam, 'ok' if okB else 'FAIL')
                if okB: src = 'D3Y'
                else: m = cnto
            if m >= cnto: m = cnto; src = 'old' if cnto <= Mhi else 'open'
            new[n] = (x6n, m, th)
            g.write('%d\t%d\t%d\t%d %d\t%d %d\t%s\t%s\t%.1f\n' % (n, Mlo, Mhi, x6o, cnto, x6n, m, src, bchk, time.time() - t1))
            g.flush()
    # filter the work list
    KEYS = W.KEYS; cnt_old = cnt_new = 0; per = {}
    with open(fopen, 'w') as f:
        for line in open(WORK):
            n, M, mask = (int(x) for x in line.split())
            if n < nlo or n > nhi: continue
            cnt_old += 1
            x6n, cntn, th = new[n]
            thn = list(th); thn[0] = min(th[0], x6n); thn[5] = min(th[5], cntn)
            assert all(((mask >> i) & 1) == (M < th[i]) for i in range(6)), (n, M, mask)   # consistency with thr065
            m2 = sum(1 << i for i in range(6) if M < thn[i])
            assert m2 & ~mask == 0
            if m2:
                cnt_new += 1; per[n] = per.get(n, 0) + 1; f.write('%d\t%d\t%d\n' % (n, M, m2))
    fit = lambda n: 1.63e-11 * n ** 4.37                     # pilot060 estimate.txt fit (est.py applies it to every n)
    cs_old = sum(fit(int(l.split()[0])) for l in open(WORK) if nlo <= int(l.split()[0]) <= nhi)
    cs_new = sum(fit(n) * k for n, k in per.items())
    with open(fsum, 'w') as h:
        h.write('recount065: n in [%d, %d], N_X6C = %d; work065.tsv points %d -> open %d; max open n %s; %.0f s\n'
                % (nlo, nhi, nx6c, cnt_old, cnt_new, max(per) if per else None, time.time() - t0))
        h.write('pilot060 fit t = 1.63e-11 n^4.37 s/point: core-s old %.3g, new %.3g; wall on 4 procs x1.25-1.5: '
                'old %.1f-%.1f h, new %.2f-%.2f h\n' % (cs_old, cs_new, cs_old / 4 * 1.25 / 3600, cs_old / 4 * 1.5 / 3600,
                                                     cs_new / 4 * 1.25 / 3600, cs_new / 4 * 1.5 / 3600))
        blocks = {}
        for n, k in per.items(): b = 15 + 25 * ((n - 15) // 25); blocks[b] = blocks.get(b, 0) + k
        h.write('open points per 25-block: ' + '; '.join('%d-%d %d' % (b, b + 24, k) for b, k in sorted(blocks.items())) + '\n')
    print(open(fsum).read())
if __name__ == '__main__':
    main()
