# Checker, structural part of the coverage of work065y / work060y (own code; the list is only read).
#
# For every n in [15, n0 - 1] and every GS-feasible M of the band (gsfeas.py, from the definition) we read the list's
# mask (0 if the point is not listed).  A dropped bit b at a feasible (n, M) is a CLAIM that some certified row closes
# type b at (n, M).  Every row used is monotone in M (closed at M0 => closed at every M >= M0 in the band; journal
# S24/S30/S40), so for each (n, b) it suffices to certify the row at the least feasible M where b is dropped:
#     Mstar(n, b) = min{ M feasible : bit b not in mask(n, M) }.
# This script writes those claims (one line per (n, b) with a drop) and the structural findings.
# usage: cov_struct.py band listfile outdir
import sys, os, hashlib
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from gsfeas import GS, band_range

N0 = {'065': 240, '060': 290}
SHA = {'065': 'a4a2b55db3d473c07a8b8014e18b65ece7be538a7a1f1b2afbc8e82ae445db75',
       '060': '27cea053cd0bc7c5e77a094db8add658a50a8842dc32b0e9aa90ec4397b5ae7b'}
BITS = [(1, 'X6'), (2, 'XV'), (4, 'D1'), (8, 'D2c'), (16, 'D2n'), (32, 'CNT')]

band, lf, outdir = sys.argv[1], sys.argv[2], sys.argv[3]
h = hashlib.sha256(open(lf, 'rb').read()).hexdigest()
if "--test-nosha" not in sys.argv:
    assert h == SHA[band], ("sha256 mismatch", h)
L = {}
for line in open(lf):
    p = line.split()
    assert len(p) == 3, line
    n, M, m = map(int, p)
    assert (n, M) not in L, ('duplicate', n, M)
    assert 1 <= m <= 63, ('mask', n, M, m)
    L[(n, M)] = m
n0 = N0[band]
nmax_list = max(k[0] for k in L)
g = GS(band_range(band, n0 + 5)[1] + 10)
out = open(os.path.join(outdir, 'struct_%s.txt' % band), 'w')
cl = open(os.path.join(outdir, 'claims_%s.tsv' % band), 'w')
cl.write('# n\tbit\tMstar\tMlo\tMhi\tlast_feasible_M_with_bit\tnfeas\n')
def P(*a):
    print(*a); print(*a, file=out)
P('list', lf, 'sha256', h, 'lines', len(L), 'max n', nmax_list)
bad = [k for k in L if not (15 <= k[0] < n0)]
P('listed points with n outside [15, n0-1]:', len(bad))
tot_feas = tot_listed_feas = 0
nonfeas_listed = []
outside = []
notdown = {b: 0 for b, _ in BITS}
for n in range(15, n0):
    Mlo, Mhi = band_range(band, n)
    feas = [M for M in range(Mlo, Mhi + 1) if g.is_gs(M, M, 2 * n - 2)]
    fs = set(feas)
    tot_feas += len(feas)
    for (nn, M) in L:
        pass
    lm = {M: L.get((n, M), 0) for M in feas}
    tot_listed_feas += sum(1 for M in feas if lm[M])
    for M in range(Mlo - 5, Mhi + 6):
        if (n, M) in L and not (Mlo <= M <= Mhi):
            outside.append((n, M))
        if (n, M) in L and Mlo <= M <= Mhi and M not in fs:
            nonfeas_listed.append((n, M))
    for b, name in BITS:
        drop = [M for M in feas if not lm[M] & b]
        sets = [M for M in feas if lm[M] & b]
        if drop:
            Ms = drop[0]
            last = sets[-1] if sets else 0
            if sets and last > Ms:
                notdown[b] += 1
            cl.write('%d\t%s\t%d\t%d\t%d\t%d\t%d\n' % (n, name, Ms, Mlo, Mhi, last, len(feas)))
# listed keys must all be inside the scanned ranges
scanned_out = [k for k in L if not (15 <= k[0] < n0)]
P('feasible points n=15..%d: %d; listed among them: %d; unlisted feasible (mask 0): %d'
  % (n0 - 1, tot_feas, tot_listed_feas, tot_feas - tot_listed_feas))
P('listed points outside the exact band:', len(outside), outside[:5])
P('listed points in band but not GS-feasible (harmless, extra work):', len(nonfeas_listed), nonfeas_listed[:5])
P('list lines accounted for:', tot_listed_feas + len(nonfeas_listed) + len(outside), 'of', len(L))
P('(n, bit) pairs where the bit is set at some M above a dropped M (bit set not a down-set):',
  {name: notdown[b] for b, name in BITS})
out.close(); cl.close()
