# Referee of Entry 284 (Claude, 2026-12-05), item 4: own driver re-checking the per-n CNT thresholds of
# results/hall_dec3/lever050/cntlev_400_596.tsv.  It does NOT import or run lever050/cntlev.py, levsetup.py, dqps_A/B.py
# or band050/worklist050.py.  One evaluation per condition at M0 = the stated CNT threshold (no bisection).
# Per type m' the option the builder claims:
#   m'=1 Ch & D2cL;  m'=2 H1 & D2P;  m'=3 H1 & D3P;  m'>=5 K5''' ;
#   m'=4 'RIII&HS4G&D4PS1' = LOC & D3lem & HSL & HS4G & D4P-VVu-S(k<=n+1)  or  'H2&D4PS3' = H2 & D4P-VVu-S(k<=n+3).
# Sources: closed forms Ch, HSL, D3lem, K5''', K4 written here (exact integers); n >= 163 (LOC3);
#   D4P-VVu-S: own split_ref.py (Part A / Part B / own Case 2 on top of the Entry 281 referee's d4pu_ref.py);
#   LOC: cntlow/cnt.py loc_block (checker A) AND cntlow/ref_cnt.py loc_n (second implementation);
#   H1/H2: half/hs3g.py (A) and half/hs3g_b.py (B); HS4G: hs4/hs4cert.py (A) and hs4cert_b.py (B);
#   D2cL: worklist070 row_ok (band070 checker A) and Bok (checker B at A's point);
#   D2P/D3P: half/dqp_A.py 'pieces' and half/dqp_B.py 'pass' (own grid search), run as subprocesses.
# modes:  full n1,n2,...      every claimed option, all conjuncts (A and B where two exist)
#         m4 nlo nhi          only the claimed m'=4 option (own split + its side conditions), every n of [nlo, nhi]
#         ctrl n M kex        control: own split at (n, M), k <= n + kex, plus LOC/D3lem at M
import os, sys, subprocess, time, importlib.util
from fractions import Fraction as F
sys.dont_write_bytecode = True
ROOT = '/path/to/erdos-708'; os.environ.setdefault('ERDOS708', ROOT); HD = ROOT + '/src/hall_dec3'
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import split_ref as S
sys.path.insert(0, HD + '/hs4'); import hs4cert as HA, hs4cert_b as HB
sys.path.insert(0, HD + '/half'); import hs3g as H3A, hs3g_b as H3B
def _load(path, name):
    spec = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m); return m
CN = _load(HD + '/cntlow/cnt.py', 'cntlow_cnt'); CR = _load(HD + '/cntlow/ref_cnt.py', 'cntlow_ref')
TSV = ROOT + '/results/hall_dec3/lever050/cntlev_400_596.tsv'
def ceilF(x): return -((-x.numerator) // x.denominator)
def Ch(n, M): return M ** 3 >= (2 * n) ** 3 * (2 * n - 1) ** 2
def HSL(n, M): return M ** 3 >= 2 * n * (2 * n - 1) ** 4 and M * M >= 8 * n * (2 * n - 1) ** 2
def D3lem(n, M): return 2 * M >= n * (n + 3)
def K5ppp(n, M): return 109 * M >= 25 * (2 * n - 1) * (n + 33)
def K4(n, M): return 71 * M >= 20 * (2 * n - 1) * (n + 15)
PY = ['nice', '-n', '19', 'python3', '-B']
def run(args, cwd):
    r = subprocess.run(PY + args, cwd=cwd, capture_output=True, text=True, timeout=1700)
    o = (r.stdout + r.stderr).strip().splitlines()
    return o[-1] if o else 'NO OUTPUT rc=%d' % r.returncode
def tab():
    T = {}
    for ln in open(TSV):
        f = ln.rstrip('\n').split('\t'); T[int(f[0])] = (int(f[1]), dict(x.split(':') for x in f[2].split(',')))
    return T
SPF = None; W = None
def init(nmax):
    global SPF, W
    SPF = HA.spf_table(ceilF(F(11, 20) * nmax * nmax) + 10)
def needW():
    global W
    if W is None:
        sys.path.insert(0, HD + '/below_n0/pilot060'); import worklist060 as W60; W = W60.W
    return W
def own_split(n, M, kex):
    row = S.SRow(F(M, n * n), n, 'half' if kex == 3 else 's38', True)
    ok, out, ns = row.check_split(stop=False)
    return ok, ns, [j for j, g in out if g is None]
def m4(n, M, opt):
    c = F(M, n * n); parts = {}
    if opt == 'RIII&HS4G&D4PS1':
        parts['LOC_A'] = CN.loc_block(c, n, n)[0]
        parts['LOC_ref'] = CR.loc_n(c, n)[0]
        parts['D3lem'] = D3lem(n, M); parts['HSL'] = HSL(n, M)
        parts['HS4G_A'] = not HA.check_n(n, c, SPF)[1]; Mb, okb = HB.ok(n, c); parts['HS4G_B'] = okb and Mb == M
        ok, ns, bad = own_split(n, M, 1); parts['D4PS1_own'] = ok
    elif opt == 'H2&D4PS3':
        M_, h1, h2 = H3A.check(n, c, SPF)[:3]; parts['H2_A'] = h2 and M_ == M; parts['H2_B'] = H3B.ok(n, c)[1]
        ok, ns, bad = own_split(n, M, 3); parts['D4PS3_own'] = ok
    else:
        return False, {'unexpected': opt}, 0, []
    return all(parts.values()), parts, ns, bad
def full(n, M, src):
    c = F(M, n * n); cs = '%d/%d' % (M, n * n); parts = {'n>=163': n >= 163}
    Wm = needW()
    # m'=1
    assert src['m1'] == 'Ch&D2cL'
    parts['Ch'] = Ch(n, M) and Wm.Ch(n, M)
    a = Wm.row_ok('D2cL', n, M); parts['D2cL_A'] = a; parts['D2cL_B'] = a and Wm.Bok('D2cL', n, M)
    # m'=2, 3: H1 and D2P / D3P
    assert src['m2'] == 'H1&D2P' and src['m3'] == 'H1&D3P'
    M_, h1, h2 = H3A.check(n, c, SPF)[:3]; h1b, h2b = H3B.ok(n, c)
    parts['H1_A'] = h1 and M_ == M; parts['H1_B'] = h1b
    for q in (2, 3):
        ra = run(['dqp_A.py', str(q), 'pieces', cs, str(n)], HD + '/half'); rb = run(['dqp_B.py', str(q), 'pass', cs, str(n)], HD + '/half')
        parts['D%dP_A' % q] = (': PASS' in ra); parts['D%dP_B' % q] = ('certified PASS' in rb)
    # m'>=5
    assert src['m5'] == 'K5ppp'
    parts['K5ppp'] = K5ppp(n, M)
    ok4, p4, ns, bad = m4(n, M, src['m4'])
    parts.update(p4)
    return all(parts.values()), parts, ns, bad
if __name__ == '__main__':
    mode = sys.argv[1]; T = tab(); t00 = time.time()
    if mode == 'full':
        ns_ = [int(x) for x in sys.argv[2].split(',')]; init(max(ns_)); needW().gsfast.tables(ceilF(F(11, 20) * max(ns_) ** 2) + 10)
        for n in ns_:
            t0 = time.time(); M, src = T[n]
            ok, parts, nsp, bad = full(n, M, src)
            print('n=%d M0=%d (c=%.5f) m4=%s: %s  [%s] split pieces %d %s %.0fs' % (n, M, M / n / n, src['m4'], 'ALL-PASS' if ok else '**FAIL**',
                  ' '.join('%s=%d' % kv for kv in parts.items()), nsp, ('failing ' + str(bad[:10])) if bad else '', time.time() - t0), flush=True)
    elif mode == 'm4':
        lo, hi = int(sys.argv[2]), int(sys.argv[3]); init(hi); bad_n = []
        for n in range(lo, hi + 1):
            t0 = time.time(); M, src = T[n]
            Mhi = ceilF(F(11, 20) * n * n) - 1
            if src['m4'] == 'open':
                ok = (M == Mhi + 1); print('n=%d m4 open, threshold %d = Mhi+1: %s' % (n, M, 'consistent' if ok else '**INCONSISTENT**'), flush=True)
                if not ok: bad_n.append(n)
                continue
            ok, parts, nsp, bad = m4(n, M, src['m4'])
            if not ok: bad_n.append(n)
            print('n=%d M0=%d (c=%.5f) m4=%s: %s [%s] split %d %s %.0fs' % (n, M, M / n / n, src['m4'], 'PASS' if ok else '**FAIL**',
                  ' '.join('%s=%d' % kv for kv in parts.items()), nsp, ('failing ' + str(bad[:10])) if bad else '', time.time() - t0), flush=True)
        print('m4 sweep [%d, %d]: %d n not passing: %s; %.0f s' % (lo, hi, len(bad_n), bad_n, time.time() - t00), flush=True)
    elif mode == 'ctrl':
        n, M, kex = int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]); init(n); c = F(M, n * n)
        ok, nsp, bad = own_split(n, M, kex)
        extra = ''
        if kex == 1: extra = ' LOC_A=%d LOC_ref=%d D3lem=%d' % (CN.loc_block(c, n, n)[0], CR.loc_n(c, n)[0], D3lem(n, M))
        else: extra = ' H2_A=%d' % H3A.check(n, c, SPF)[2]
        print('control n=%d M0=%d (c=%.5f; stated thr %d) D4P-VVu-S(k<=n+%d) own: %s (split %d, failing %s)%s; %.0f s'
              % (n, M, M / n / n, T[n][0], kex, 'PASS' if ok else 'NOT CERTIFIED', nsp, bad[:8], extra, time.time() - t00), flush=True)
