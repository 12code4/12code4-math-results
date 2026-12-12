# Third opinion: compare the list's effective per-(n, bit) closing points with REF-3's own thresholds
# (results/hall_dec3/referee_bands/band060/out/thr060_mine.tsv, n = 15..233, written by REF-3's cov.py before it was
# stopped).  For each (n, bit): list_first = least feasible M where the list drops the bit (None = never dropped);
# ref_first = least feasible M >= REF-3's threshold (None = REF-3 keeps the bit open on the whole band).
# usage: cmp_ref3.py band ref_thr.tsv claims.tsv
import sys, os, collections
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from gsfeas import GS, band_range
band, rf, cf = sys.argv[1:4]
KEYS = ['X6', 'XV', 'D1', 'D2c', 'D2n', 'CNT']
ref = {}
for l in open(rf):
    p = l.rstrip('\n').split('\t')
    ref[int(p[0])] = (int(p[1]), int(p[2]), list(map(int, p[3].split())))
lst = {}
for l in open(cf):
    if l.startswith('#'): continue
    p = l.split('\t'); lst[(int(p[0]), p[1])] = int(p[2])
g = GS(band_range(band, max(ref) + 1)[1] + 10)
cnt = collections.Counter(); ex = collections.defaultdict(list)
for n in sorted(ref):
    Mlo, Mhi, th = ref[n]
    assert (Mlo, Mhi) == band_range(band, n)
    feas = [M for M in range(Mlo, Mhi + 1) if g.is_gs(M, M, 2 * n - 2)]
    for i, b in enumerate(KEYS):
        lf = lst.get((n, b))
        rfst = next((M for M in feas if M >= th[i]), None)
        if lf == rfst: k = 'equal'
        elif rfst is None or (lf is not None and lf < rfst): k = 'list drops earlier than REF-3 (REF-3 would flag)'
        else: k = 'REF-3 closes earlier (list conservative)'
        cnt[(b, k)] += 1
        if k != 'equal' and len(ex[(b, k)]) < 5: ex[(b, k)].append((n, lf, rfst))
print('band %s, n = %d..%d, REF-3 thresholds vs the list' % (band, min(ref), max(ref)))
for (b, k), v in sorted(cnt.items()):
    print('  %-4s %-50s %4d  %s' % (b, k, v, ex.get((b, k), '')))
