# band055: row D4P (S38) with a finer piece grid: pieces [Y_j, Y_{j+1}), Y_j = (4 + j/D) y_o(M0), rho_j = rho_4(4 + (j+1)/D)
# from the VVs table on the same grid (vvs_fine.py; S38 used D = 20).  The row and both checkers are S38's, imported
# read-only and unchanged (d4low/d4p_A.py = checker A, d4low/d4p_B.py = checker B); this wrapper only replaces their
# piece width H and their rho table (module globals) before any call.  S38 s.3: any partition of the y_V-range into
# pieces is valid as long as rho_j >= rho_4(sup of the spread on the piece) = rho_4(s_{j+1}) (rho_4 nondecreasing).
# usage: d4pf.py D table A-sweep c lo hi | A-fail c n | A-pieces c n | B-pass c n | B-fail c n | B-sample c lo hi cnt seed
#        | B-at-A c n | B-atA-range c lo hi   (checker B at checker A's per-piece (T, lam); B's own search where it cannot)
import sys, os, time, random
sys.dont_write_bytecode = True
from fractions import Fraction as F
sys.path.insert(0, '/path/to/erdos-708/src/hall_dec3/d4low')
import d4p_A as PA, d4p_B as PB
def setup(D, table):
    rho = {}
    for line in open(table):
        if not line.startswith('#'):
            s_, r_ = line.split()[:2]; rho[F(s_)] = F(r_)
    H = F(1, D)
    assert all(F(4) + j * H in rho for j in range(1, 3 * D + 1))          # every piece end up to s = 7 is tabulated
    PA.H = H; PA.RHO.clear(); PA.RHO.update(rho)
    PB.H = H; PB.RH.clear(); PB.RH.update(rho); PB.SMAX = max(rho)
    return rho
def A_ok(c, n): return PA.check_n(c, n)[0]
def B_ok(c, n): return PB.Row(c, n).passes()[0]
def B_recheck(c, n, usedA):
    """checker B at (c, n), piece by piece at checker A's grid point (T_j, lam_j); a piece that A called empty but B
    does not, or whose A point B cannot certify, falls back to B's own search (piece_pass).  True = certified PASS."""
    ga = dict(usedA); row = PB.Row(c, n)
    for pc in row.pcs:
        if pc['empty']: continue
        g = ga.get(pc['j'])
        if isinstance(g, tuple) and row.case1(pc, g[0]) and row.case2(pc, g[0], g[1]): continue
        if row.piece_pass(pc) is None: return False
    return True
if __name__ == '__main__':
    D, table, mode = int(sys.argv[1]), sys.argv[2], sys.argv[3]; setup(D, table)
    c = F(sys.argv[4]); t0 = time.time(); tag = 'D4P(H=1/%d)' % D
    if mode == 'A-sweep':
        lo, hi = int(sys.argv[5]), int(sys.argv[6]); last = None; cnt = {}
        for n in range(lo, hi + 1):
            ok, used = PA.check_n(c, n)
            if not ok: last = n
            else:
                for jj, g in used: k = 'empty' if g == 'empty' else 'cert'; cnt[k] = cnt.get(k, 0) + 1
        print('%s checker A  c=%s  n in [%d, %d]: last failing n = %s (row holds on [%s, %d]); pieces %s; %.0f s'
              % (tag, c, lo, hi, last, (last + 1) if last else lo, hi, cnt, time.time() - t0), flush=True)
    elif mode == 'A-fail':
        n = int(sys.argv[5]); fd = PA.certify_fail(c, n)
        print('%s checker A  c=%s  n=%d: pieces with every grid point certified failing: %s; %.0f s'
              % (tag, c, n, fd if fd else 'NONE (not certified failing)', time.time() - t0))
    elif mode == 'A-pieces':
        n = int(sys.argv[5]); ok, used = PA.check_n(c, n, detail=True)
        print('%s checker A  c=%s n=%d: %s; failing pieces %s; %.1f s' % (tag, c, n, 'PASS' if ok else 'FAIL',
              [j for j, g in used if g is None], time.time() - t0))
    elif mode == 'B-pass':
        n = int(sys.argv[5]); ok, info = PB.Row(c, n).passes()
        print('%s checker B  c=%s n=%d: %s; %.1f s' % (tag, c, n, 'certified PASS' if ok else 'not certified (%s)' % (info,), time.time() - t0))
    elif mode == 'B-fail':
        # builder 2026-12-04 evening: checker B first tries the pieces that checker A certified failing (A only picks
        # the candidate; B certifies every grid point of that piece failing on its own); B's full scan otherwise.
        n = int(sys.argv[5]); row = PB.Row(c, n); j = None
        for jA in PA.certify_fail(c, n):
            for pc in row.pcs:
                if pc['j'] != jA or pc['empty']: continue
                if all(row.case1(pc, T, cert=True) or all(row.case2(pc, T, lam, cert=True) for lam in PB.LAMS) for T in PB.TG):
                    j = jA
            if j is not None: break
        if j is None: j = row.fails()
        print('%s checker B  c=%s n=%d: %s; %.1f s' % (tag, c, n, ('piece %s: every grid point certified FAILING' % j) if j is not None
              else 'NOT certified failing', time.time() - t0))
    elif mode == 'B-at-A':
        n = int(sys.argv[5]); ok, used = PA.check_n(c, n); okB = ok and B_recheck(c, n, used)
        print('%s A %s, B at A points %s; c=%s n=%d; %.1f s' % (tag, ok, okB, c, n, time.time() - t0))
    elif mode == 'B-atA-range':
        lo, hi = int(sys.argv[5]), int(sys.argv[6]); bad = []
        for n in range(lo, hi + 1):
            ok, used = PA.check_n(c, n)
            if not (ok and B_recheck(c, n, used)): bad.append(n)
        print('%s checker B at checker A per-piece grid points (own search where needed)  c=%s: every n in [%d, %d] '
              '(%d values): not certified %s; %.0f s' % (tag, c, lo, hi, hi - lo + 1, bad if bad else 'none', time.time() - t0))
    elif mode == 'B-sample':
        lo, hi, cnt, seed = (int(x) for x in sys.argv[5:9]); rnd = random.Random(seed)
        ns = sorted(set(rnd.randint(lo, hi) for _ in range(cnt))); bad = [n for n in ns if not B_ok(c, n)]
        print('%s checker B  c=%s: %d values of n in [%d, %d] (uniform, seed %d): not certified %s; %.0f s'
              % (tag, c, len(ns), lo, hi, seed, bad if bad else 'none', time.time() - t0))
