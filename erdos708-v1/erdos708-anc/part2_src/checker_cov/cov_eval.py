# Checker: evaluate every closure claim of claims_<band>.tsv (from cov_struct.py) with the checker's own row code.
# A claim (n, bit, Mstar) says: type `bit` is closed by a certified row at every feasible M >= Mstar of this n.
# Rows per bit (pilot060 note §2 table, lower060 note §7, as stated there), each evaluated at M0 = Mstar:
#   X6  : X6C                                  (own, rows_chk.x6c_find)
#   XV  : XV7                                  (own, rows_chk.xv7_find)
#   D1  : S1 and D1L                           (own)
#   D2c : Ch and D2cL                          (own)
#   D2n : HSL and D2nL                         (own)
#   CNT : n >= NLOC, split, HSL, Ch, K4, K5, D2cL, D2nL, D3Y, and LOC at (n, Mstar)   (own, loc_own.py)
# All rows are monotone in M (journal S24/S27/S30/S40), so a pass at Mstar covers every M >= Mstar.
# Informational: the same test at the largest feasible M below Mstar where the list keeps the bit ("prev"); a pass
# there only means the list is more conservative than needed (harmless).
# usage: cov_eval.py band claims.tsv out.tsv [--prev]     (resumable: skips (n, bit) already in out.tsv)
import sys, os, time
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from rows_chk import find_pass, x6c_find, xv7_find, HALL
from loc_own import loc

NLOC = {'065': 102, '060': 105}


def fmt(r):
    return '%s,%s' % (r[0], r[1]) if isinstance(r, tuple) else str(r)


def check(band, n, bit, M):
    """returns (ok, detail string)"""
    if bit == 'X6':
        T, why = x6c_find(n, M)
        return (T is not None), ('X6C@T=%s' % T if T is not None else 'X6C:fail:%s' % (why,))
    if bit == 'XV':
        r, why = xv7_find(n, M)
        return (r is not None), ('XV7@%s' % fmt(r) if r is not None else 'XV7:fail:%s' % (why,))
    need = {'D1': ('S1', ['D1L']), 'D2c': ('Ch', ['D2cL']), 'D2n': ('HSL', ['D2nL']),
            'CNT': (None, ['D2cL', 'D2nL', 'D3Y'])}[bit]
    det = []
    ok = True
    if bit == 'CNT':
        for h in ('split', 'HSL', 'Ch', 'K4', 'K5'):
            if not HALL[h](n, M):
                ok = False; det.append('%s:fail' % h)
        if n < NLOC[band]:
            ok = False; det.append('n<NLOC')
    else:
        if not HALL[need[0]](n, M):
            ok = False; det.append('%s:fail' % need[0])
    for row in need[1]:
        r, why = find_pass(row, n, M)
        if r is None:
            ok = False; det.append('%s:fail:%s' % (row, why if isinstance(why, str) else why[0]))
        else:
            det.append('%s@%s' % (row, fmt(r)))
        if not ok:
            break
    if ok and bit == 'CNT':
        p, sl, wk = loc(n, M)
        det.append('LOC:%s,slack=%s,k=%s' % ('pass' if p else 'FAIL', sl, wk))
        ok = ok and p
    return ok, ';'.join(det)


if __name__ == '__main__':
    band, cf, of = sys.argv[1], sys.argv[2], sys.argv[3]
    prev = '--prev' in sys.argv
    only = [a.split('=')[1] for a in sys.argv if a.startswith('--bits=')]
    only = set(only[0].split(',')) if only else None
    done = set()
    if os.path.exists(of):
        for line in open(of):
            if not line.startswith('#'):
                p = line.split('\t'); done.add((int(p[0]), p[1]))
    f = open(of, 'a')
    if os.path.getsize(of) == 0:
        f.write('# n\tbit\tMstar\tverdict\tdetail\tprevM\tprev_own\tsec\n')
    for line in open(cf):
        if line.startswith('#'):
            continue
        p = line.split('\t')
        n, bit, Ms, last = int(p[0]), p[1], int(p[2]), int(p[5])
        if (n, bit) in done or (only and bit not in only):
            continue
        t0 = time.time()
        ok, det = check(band, n, bit, Ms)
        pv, pdet = '-', '-'
        if prev and last and last < Ms:
            pok, pd = check(band, n, bit, last)
            pv, pdet = str(last), ('PASS(list conservative)' if pok else 'fail(own threshold = list)')
        f.write('%d\t%s\t%d\t%s\t%s\t%s\t%s\t%.1f\n' % (n, bit, Ms, 'OK' if ok else 'NOT-CONFIRMED', det, pv, pdet,
                                                      time.time() - t0))
        f.flush()
