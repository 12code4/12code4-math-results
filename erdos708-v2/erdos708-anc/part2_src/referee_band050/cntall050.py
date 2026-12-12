# Referee (Claude, 2026-12-05), band050 item 3, part C: at EVERY n with a CNT closure (n in [474, 596]), re-check at
# M0 = thr_CNT(n): the route's exact side conditions (own integer code), Hall-small (H1)/(H2) or HS4G with the
# independent checker-B programs (hs3g_b, hs4cert_b), and the binding row D4P-VVu with the Entry-281 referee's
# independent program d4pu_ref.py (mode half = k <= n+3 for route IV, mode s38 = k <= n+1 for route III, only where K4
# fails).  D2P/D3P/D2cL/D2nL/D3Y/LOC are re-checked only on the rowcheck050 sample.  usage: cntall050.py thr050.tsv lo hi
import sys, os, subprocess, time
from fractions import Fraction as F
sys.dont_write_bytecode = True
HD = '/path/to/erdos-708/src/hall_dec3'
sys.path.insert(0, HD + '/half'); import hs3g_b as H3B
sys.path.insert(0, HD + '/hs4'); import hs4cert_b as HB
sys.path.insert(0, HD + '/referee_vvu_fresh'); import d4pu_ref as R
lo, hi = int(sys.argv[2]), int(sys.argv[3]); bad = []; cnt = {}
for ln in open(sys.argv[1]):
    if ln.startswith('#'): continue
    f = ln.rstrip('\n').split('\t'); n = int(f[0])
    if not (lo <= n <= hi): continue
    Mhi = int(f[2]); M = int(f[5].split()[5]); src = dict(x.split(':') for x in f[6].split(','))['CNT']
    if M > Mhi: cnt['open'] = cnt.get('open', 0) + 1; continue
    c = F(M, n * n); t0 = time.time(); why = []
    Ch = M ** 3 >= (2 * n) ** 3 * (2 * n - 1) ** 2
    if src == 'IV':
        h1, h2 = H3B.ok(n, c)
        conds = dict(n163=n >= 163, K5ppp=109 * M >= 25 * (2 * n - 1) * (n + 33), Ch=Ch, H1=h1, H2=h2)
        conds['D4PU'] = R.Row(c, n, 'half', True).check()[0]
    elif src == 'III':
        K4 = 71 * M >= 20 * (2 * n - 1) * (n + 15)
        conds = dict(c815=15 * M >= 8 * n * n, D3lem=2 * M >= n * (n + 3), Ch=Ch, K5=21 * M >= 5 * (2 * n - 1) * (n + 31),
                     HSL=M ** 3 >= 2 * n * (2 * n - 1) ** 4 and M * M >= 8 * n * (2 * n - 1) ** 2)
        if not K4:
            conds['HS4G'] = HB.ok(n, c)[1]; conds['D4PU3'] = R.Row(c, n, 's38', True).check()[0]
        else: conds['K4'] = True
    else: conds = {'unexpected_' + src: False}
    ok = all(conds.values()); cnt[src] = cnt.get(src, 0) + 1
    if not ok: bad.append((n, M, src, [k for k, v in conds.items() if not v]))
    print('n=%d CNT@%d (%s, c=%.5f): %s %s %.1fs' % (n, M, src, float(c), 'OK' if ok else 'FAIL', conds, time.time() - t0), flush=True)
print('n in [%d, %d]: closures by source %s; failures %s' % (lo, hi, cnt, bad or 'none'))
