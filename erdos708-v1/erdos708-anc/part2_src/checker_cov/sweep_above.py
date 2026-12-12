# Checker: the band rows above n0, with the checker's own row code (not part of the coverage proper; a cheap
# cross-check of item (i) "rows close every n >= n0").  For every n in [nlo, nhi] and M0 = ceil(c n^2) (every
# integer M of the band is >= M0, and every row is monotone in M), test each type's closure:
#   X6: X6C;  XV: XV7;  D1: S1 & D1L;  D2c: Ch & D2cL;  D2n: HSL & D2nL;
#   CNT: n >= NLOC, split, HSL, Ch, K4, K5, D2cL, D2nL, D3Y (only up to n = 446: above it the authors use D3Lv,
#        S33/S36, not re-implemented here), LOC (own).
# usage: sweep_above.py band nlo nhi out.tsv      (resumable)
import sys, os, time
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from cov_eval import check
from gsfeas import band_range

band, nlo, nhi, of = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
done = set()
if os.path.exists(of):
    done = {int(l.split('\t')[0]) for l in open(of) if not l.startswith('#')}
f = open(of, 'a')
for n in range(nlo, nhi + 1):
    if n in done:
        continue
    t0 = time.time()
    M0 = band_range(band, n)[0]
    res = []
    allok = True
    for bit in ('X6', 'XV', 'D1', 'D2c', 'D2n', 'CNT'):
        if bit == 'CNT' and n > 446:
            # D3Y not used by the authors above 446 (D3Lv there); check the other CNT conjuncts and LOC only
            import rows_chk, loc_own
            ok = all(rows_chk.HALL[h](n, M0) for h in ('split', 'HSL', 'Ch', 'K4', 'K5'))
            for row in ('D2cL', 'D2nL'):
                ok = ok and rows_chk.find_pass(row, n, M0)[0] is not None
            p = loc_own.loc(n, M0)
            ok = ok and p[0]
            res.append('CNT-noD3:%s,LOCslack=%s' % ('ok' if ok else 'FAIL', p[1]))
        else:
            ok, det = check(band, n, bit, M0)
            res.append('%s:%s' % (bit, ('ok' if ok else 'FAIL') + ('' if ok else '(' + det + ')')))
        allok = allok and ok
    f.write('%d\t%d\t%s\t%s\t%.1f\n' % (n, M0, 'ALLOK' if allok else 'SOMEFAIL', ' '.join(res), time.time() - t0))
    f.flush()
