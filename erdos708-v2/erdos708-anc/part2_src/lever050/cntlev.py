# lever050 (Claude, 2026-12-05): per-n CNT (|V| >= 3) thresholds on the strip n^2/2 <= M < 0.55 n^2 with
#   (1) the per-type mixed tree (note lever050 s.3): every |V| >= 3 violator obeys LOC3 (n >= 163, every M >= n^2/2), so
#       the Regime IV rows apply to every type; where additionally RIII = LOC(M) & D3lem & HSL hold, the Regime III rows
#       apply too.  Per type m' = |V_min| any applicable option closes it:
#         m'=1: Ch & D2cL
#         m'=2: H1 & D2P            | RIII & D2nL (M >= 8n^2/15)
#         m'=3: H1 & D3P            | RIII & D3Y
#         m'=4: H2 & D4P-VVu-S(k<=n+3) | RIII & K4 | RIII & HS4G & D4P-VVu-S(k<=n+1)
#         m'>=5: K5''' | RIII & K5
#       D4P-VVu-S = the D4P-VVu row with the split-by-R lever (lever050/dqps_A.py, B: dqps_B.py); unsplit pieces as before.
#   (2) each option's threshold = least M found by bisection (checker A) at which all its conjuncts pass at M0 = M (each
#       conjunct's certificate at M0 covers every M >= M0); type threshold = min over options; CNT threshold = max over
#       types; every option that realises a type minimum is re-certified by checker B at its own closing point (if B
#       fails, that option is dropped and the type minimum recomputed).
# Imports band050/worklist050 read-only (its rows, checkers, B-rechecks).  Output one line per n.
# usage: cntlev.py out.tsv nlo nhi [step]
import sys, time
sys.dont_write_bytecode = True
sys.path.insert(0, '/path/to/erdos-708/src/hall_dec3/band050')
sys.path.insert(0, '/path/to/erdos-708/src/hall_dec3/lever050')
from fractions import Fraction as F
import worklist050 as WL
import levsetup as L
W = WL.W
CA = {1: {}, 3: {}}; SPLIT = {}

def d4s_ok(kex, n, M):
    a = L.SA[kex]; ok, u = a.check_n_split(F(M, n * n), n, cache=CA[kex])
    if ok: SPLIT[(kex, n, M)] = u
    return ok
def d4s_B(kex, n, M):
    b = L.SB[kex]; c = F(M, n * n); ga = dict(SPLIT[(kex, n, M)]); row = b.Row(c, n); ns = 0
    for pc in row.pcs:
        if pc['empty']: continue
        g = ga.get(pc['j'])
        if isinstance(g, tuple) and g[0] == 's':
            ns += 1
            if not row.split_pass(pc, g[1], g[2], g[3]): return False, ns
        elif isinstance(g, tuple) and row.case1(pc, g[0]) and row.case2(pc, g[0], g[1]): continue
        elif row.piece_pass(pc) is None: return False, ns
    return True, ns

def thr_conj(n, conds, lo, hi):
    """least M in [lo, hi] (bisection) with every condition true at M, conditions bisected one after another with the
    lower end raised to the previous one's threshold; hi + 1 if none.  Returns (M, per-condition thresholds)."""
    per = []
    for name, f in conds:
        m = WL.bis(lambda M: f(n, M), lo, hi)
        per.append((name, m))
        if m > hi: return hi + 1, per
        lo = m
    # all conditions are tested at the final lo (the earlier ones passed at their own thresholds <= lo; certificates
    # cover M >= threshold), so the conjunction holds for every M >= lo.
    return lo, per

def work(n):
    t0 = time.time(); WL.used.clear(); W._used.clear(); SPLIT.clear(); CA[1].clear(); CA[3].clear()
    Mlo = WL.ceilF(F(1, 2) * n * n); Mhi = WL.ceilF(F(11, 20) * n * n) - 1; M815 = max(Mlo, WL.ceilF(F(8, 15) * n * n))
    if n < WL.NLOC3: return n, Mhi + 1, 'n<163', '-', time.time() - t0
    H1 = ('H1', lambda n, M: WL.hsA(n, M)[0]); H2 = ('H2', lambda n, M: WL.hsA(n, M)[1])
    RIII = [('LOC', WL.LOC), ('D3lem', W.D3lem), ('HSL', W.HSL)]
    opts = {
      'm1': [('Ch&D2cL', [('Ch', W.Ch), ('D2cL', lambda n, M: W.row_ok('D2cL', n, M))], Mlo)],
      'm2': [('H1&D2P', [H1, ('D2P', lambda n, M: WL.dqp_ok(2, n, M))], Mlo),
             ('RIII&D2nL', RIII + [('D2nL', lambda n, M: W.row_ok('D2nL', n, M))], M815)],
      'm3': [('H1&D3P', [H1, ('D3P', lambda n, M: WL.dqp_ok(3, n, M))], Mlo),
             ('RIII&D3Y', RIII + [('D3Y', WL.D3Y_ok)], Mlo)],
      'm4': [('H2&D4PS3', [H2, ('D4PS3', lambda n, M: d4s_ok(3, n, M))], Mlo),
             ('RIII&K4', RIII + [('K4', WL.K4)], Mlo),
             ('RIII&HS4G&D4PS1', RIII + [('HS4G', WL.HS4G_A), ('D4PS1', lambda n, M: d4s_ok(1, n, M))], Mlo)],
      'm5': [('K5ppp', [('K5ppp', WL.K5ppp)], Mlo), ('RIII&K5', RIII + [('K5', WL.K5)], Mlo)]}
    res = {}; log = []
    for t, ol in opts.items():
        best = None
        for name, conds, lo in ol:
            hi = Mhi if best is None else min(Mhi, best[1] - 1)      # only look below the best option so far
            m, per = thr_conj(n, conds, lo, hi)
            log.append('%s:%s=%s' % (t, name, m if m <= hi else ('open' if hi == Mhi else 'none<%d' % (hi + 1))))
            if m <= hi:
                okB, tag = Bcheck(name, n, m)
                log.append('B(%s@%d)=%s%s' % (name, m, 'ok' if okB else 'FAIL', tag))
                if okB: best = (name, m)
        res[t] = best
    thr = max((res[t][1] if res[t] else Mhi + 1) for t in res)
    src = ','.join('%s:%s' % (t, res[t][0] if res[t] else 'open') for t in res)
    return n, thr, src, ';'.join(log), time.time() - t0

def Bcheck(name, n, m):
    """checker B for the B-checked conjuncts of option `name` at its closing point m (exact closed-form conditions
    Ch, K4, K5, K5ppp, D3lem, LOC, HSL are as in worklist050, which re-checks none of them)."""
    c = F(m, n * n); tag = ''
    if name == 'Ch&D2cL': return W.Bok('D2cL', n, m), tag
    if name == 'H1&D2P': return WL.hsB(n, m)[0] and WL.dqp_Brecheck(WL.QB[2], c, n, WL.used[('D2P', n, m)]), tag
    if name == 'H1&D3P': return WL.hsB(n, m)[0] and WL.dqp_Brecheck(WL.QB[3], c, n, WL.used[('D3P', n, m)]), tag
    if name == 'RIII&D2nL': return W.Bok('D2nL', n, m), tag
    if name == 'RIII&D3Y':
        WL.setB_D3Y(); T, lam = WL.used[('D3Y', n, m)]; return WL.d3y.checkB(c, n, T, lam), tag
    if name == 'H2&D4PS3':
        ok, ns = d4s_B(3, n, m); return WL.hsB(n, m)[1] and ok, '(split %d)' % ns
    if name == 'RIII&HS4G&D4PS1':
        ok, ns = d4s_B(1, n, m); return WL.HS4G_B(n, m) and ok, '(split %d)' % ns
    return True, tag                                              # RIII&K4, K5ppp, RIII&K5: exact conditions

if __name__ == '__main__':
    outf, nlo, nhi = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); step = int(sys.argv[4]) if len(sys.argv) > 4 else 1
    W.gsfast.tables(WL.ceilF(F(11, 20) * nhi * nhi) + 10); WL.SPF = WL.HA.spf_table(WL.ceilF(F(11, 20) * nhi * nhi) + 10)
    with open(outf, 'a') as f:
        for n in range(nlo, nhi + 1, step):
            n_, thr, src, log, dt = work(n)
            f.write('%d\t%d\t%s\t%s\t%.1f\n' % (n_, thr, src, log, dt)); f.flush()
