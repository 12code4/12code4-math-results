# Referee (Claude, 2026-12-05), band050 item 3, part B: re-evaluate, at the recorded threshold thr_b(n) of thr050.tsv,
# every row that closes a bit (no bisection; one evaluation at M0 = thr).  Own driver; it does NOT import or run
# band050/worklist050.py.  Row checkers are the earlier reference checkers (worklist070 rows via worklist060, x6c, d3y,
# cntlow LOC, hs3g/hs3g_b, hs4cert/_b, half/dqp_A, dqp_B, dqpuf, d4puf, xv6low new6a/new6b) plus the Entry-281 referee's
# independent programs referee_vvu_fresh/d4pu_ref.py (D4P-VVu, both modes) and x6c_ref.py (X6C).
# Checks per bit: the route's side conditions (n >= 163 for route IV; thr >= 8n^2/15 for route III; thr = Mlo for the
# c = 1/2 closures) and every row of the route, checker A and checker B (B with its own grid search), D4P-VVu also by
# d4pu_ref.  usage: rowcheck050.py thr050.tsv n1,n2,...
import os, sys, subprocess, time
from fractions import Fraction as F
sys.dont_write_bytecode = True
ROOT = '/path/to/erdos-708'; os.environ.setdefault('ERDOS708', ROOT); HD = ROOT + '/src/hall_dec3'
sys.path.insert(0, HD + '/below_n0/pilot060'); import worklist060 as W60; W = W60.W
sys.path.insert(0, HD + '/lower060'); import d3y, x6c
sys.path.insert(0, HD + '/hs4'); import hs4cert as HA, hs4cert_b as HB
sys.path.insert(0, HD + '/half'); import hs3g as H3A, hs3g_b as H3B
import importlib.util
spec = importlib.util.spec_from_file_location('cntlow_cnt', HD + '/cntlow/cnt.py'); CN = importlib.util.module_from_spec(spec); spec.loader.exec_module(CN)
RES = ROOT + '/results/hall_dec3'
RHO = RES + '/half/eve/vvs_q4_d200_s75.txt'; UT = RES + '/half/vvu/vvu_q4_d200_s75.txt'
PY = ['nice', '-n', '19', 'python3', '-B']
def run(args, cwd):
    r = subprocess.run(PY + args, cwd=cwd, capture_output=True, text=True, timeout=1700)
    return (r.stdout + r.stderr).strip().splitlines()[-1] if (r.stdout + r.stderr).strip() else 'NO OUTPUT rc=%d' % r.returncode
def has(s, *keys): return all(k in s for k in keys)
def ceilF(x): return -((-x.numerator) // x.denominator)
def K5(n, M): return 21 * M >= 5 * (2 * n - 1) * (n + 31)
def K5ppp(n, M): return 109 * M >= 25 * (2 * n - 1) * (n + 33)
KEYS = ['X6', 'XV', 'D1', 'D2c', 'D2n', 'CNT']
T = {}
for ln in open(sys.argv[1]):
    if ln.startswith('#'): continue
    f = ln.rstrip('\n').split('\t'); T[int(f[0])] = (int(f[1]), int(f[2]), list(map(int, f[5].split())),
                                                        dict(x.split(':') for x in f[6].split(',')))
ns = [int(x) for x in sys.argv[2].split(',')]
SPF = HA.spf_table(ceilF(F(11, 20) * max(ns) ** 2) + 10)
W.gsfast.tables(ceilF(F(11, 20) * max(ns) ** 2) + 10)
def rowAB(name, n, M):
    try:
        a = W.row_ok(name, n, M)
    except AssertionError:                 # checker A asserts the row's cmin: below it the row is not available
        return False, False
    b = a and W.Bok(name, n, M)
    return a, b
def dq(q, n, M):
    c = '%d/%d' % (M, n * n)
    a = run(['dqp_A.py', str(q), 'pieces', c, str(n)], HD + '/half')
    b = run(['dqp_B.py', str(q), 'pass', c, str(n)], HD + '/half')
    return ('PASS' in a and 'FAIL' not in a), ('certified PASS' in b), a[:60], b[:80]
def d4(mode, n, M):
    c = '%d/%d' % (M, n * n)
    drv = 'dqpuf.py' if mode == 'half' else 'd4puf.py'
    a = run([drv, '200', RHO, UT, 'A-pieces', c, str(n)], HD + '/half')
    b = run([drv, '200', RHO, UT, 'B-pass', c, str(n)], HD + '/half')
    r = run(['d4pu_ref.py', mode, '1', 'list', c, str(n)], HD + '/referee_vvu_fresh')
    return ('PASS' in a and 'FAIL' not in a), ('certified PASS' in b or ('PASS' in b and 'not' not in b)), ('not certified none' in r), a[:70], b[:90], r[:90]
for n in ns:
    t0 = time.time(); Mlo, Mhi, th, src = T[n]; out = []; allok = True
    for i, k in enumerate(KEYS):
        M = th[i]
        if M > Mhi: out.append('%s:open' % k); continue
        s = src[k]; ok = True; info = ''
        if k == 'X6':
            if s == 'X6C' and n >= 146:
                ok = (M == Mlo); r = run(['x6c_ref.py', '1/2', 'list', str(n)], HD + '/referee_vvu_fresh')
                ok = ok and ('none' in r or 'not certified []' in r or 'bad=[]' in r); info = r[-70:]
            elif s == 'X6C':
                Ta = x6c.leastT(n, M); ok = Ta is not None and x6c.checkB(n, M, Ta)
                r = run(['x6c_ref.py', '%d/%d' % (M, n * n), 'list', str(n)], HD + '/referee_vvu_fresh')
                info = 'A T=%s B=%s ref: %s' % (Ta, ok, r[-60:]); ok = ok and ('none' in r or '[]' in r)
            else: ok = False; info = 'unexpected source ' + s
        elif k == 'XV':
            if s == 'XV7' and n >= 231 and M == Mlo:
                a = run(['new6a.py', 'sweep', '1/2', str(n), str(n)], HD + '/xv6low')
                b = run(['new6b.py', 'pass', '1/2', str(n)], HD + '/xv6low')
                ok = ('no certified pass at []' in a) and ('None' not in b); info = 'A:%s | B:%s' % (a[-50:], b[-50:])
            else: ok = False; info = 'unexpected ' + s
        elif k == 'D1':
            a, b = rowAB('D1L', n, M); ok = W.S1(n, M) and a and b; info = 'S1 %s D1L A %s B %s' % (W.S1(n, M), a, b)
        elif k == 'D2c':
            a, b = rowAB('D2cL', n, M); ok = W.Ch(n, M) and a and b; info = 'Ch %s D2cL A %s B %s' % (W.Ch(n, M), a, b)
        elif k == 'D2n':
            if s == 'D2P':
                h1 = H3A.check(n, F(M, n * n), SPF)[1]; h1b = H3B.ok(n, F(M, n * n))[0]
                a, b, sa, sb = dq(2, n, M); ok = h1 and h1b and a and b; info = 'H1 A %s B %s D2P A %s B %s' % (h1, h1b, a, b)
            elif s == 'D2nL':
                a, b = rowAB('D2nL', n, M); ok = 15 * M >= 8 * n * n and W.HSL(n, M) and a and b; info = 'HSL D2nL A %s B %s' % (a, b)
            else: ok = False; info = 'unexpected ' + s
        elif k == 'CNT':
            c = F(M, n * n)
            if s == 'IV':
                M_, h1, h2 = H3A.check(n, c, SPF)[:3]; h1b, h2b = H3B.ok(n, c)
                ca, cb = rowAB('D2cL', n, M)
                p2 = dq(2, n, M); p3 = dq(3, n, M); p4 = d4('half', n, M)
                parts = dict(n163=n >= 163, K5ppp=K5ppp(n, M), Ch=W.Ch(n, M), H1=h1 and h1b, H2=h2 and h2b, D2cL=ca and cb,
                             D2P=p2[0] and p2[1], D3P=p3[0] and p3[1], D4PU_A=p4[0], D4PU_B=p4[1], D4PU_ref=p4[2])
                ok = all(parts.values()); info = ' '.join('%s=%d' % kv for kv in parts.items())
                if not ok: info += ' || ' + ' | '.join(p4[3:])
            elif s == 'III':
                ca, cb = rowAB('D2cL', n, M); na, nb = rowAB('D2nL', n, M)
                W.A.setrow('D3Y'); yA = None
                for TL in d3y.fl_cands(c, n, maxc=4):
                    if d3y.checkA(c, n, n, *TL)[0]: yA = TL; break
                W.B.RN = 'D3Y'; (W.B.Q, W.B.DM, W.B.UQ, W.B.EQ, W.B.KEX, W.B.CV, W.B.KAP, W.B.VVT, W.B.YCAP, W.B.KC, W.B.YMQ) = W.B.ROWS['D3Y']
                yB = yA is not None and d3y.checkB(c, n, *yA)
                parts = dict(c815=15 * M >= 8 * n * n, D3lem=W.D3lem(n, M), HSL=W.HSL(n, M), Ch=W.Ch(n, M), K5=K5(n, M),
                             LOC=CN.loc_block(c, n, n)[0], D2cL=ca and cb, D2nL=na and nb, D3Y=yA is not None and yB)
                if W.K4(n, M): parts['K4'] = True
                else:
                    ha = not HA.check_n(n, c, SPF)[1]; hb = HB.ok(n, c)[1]; p4 = d4('s38', n, M)
                    parts.update(HS4G=ha and hb, D4PU3_A=p4[0], D4PU3_B=p4[1], D4PU3_ref=p4[2])
                ok = all(parts.values()); info = ' '.join('%s=%d' % kv for kv in parts.items())
            else: ok = False; info = 'unexpected ' + s
        allok = allok and ok
        out.append('%s@%d(%s):%s[%s]' % (k, M, s, 'OK' if ok else 'FAIL', info))
    print('n=%d %s  %s  %.0fs' % (n, 'ALL-OK' if allok else '**PROBLEM**', ' ; '.join(out), time.time() - t0), flush=True)
