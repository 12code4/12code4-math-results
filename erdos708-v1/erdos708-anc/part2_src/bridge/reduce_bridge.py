# Reduced bridge lists for the 0.77 and 0.9 bands (JOURNAL Entry Q1 s.4 (ii)): a type closed by a proof row at some
# M0 in [0.7 n^2, 0.77 n^2) (thr070v.tsv threshold <= Mhi, a certified pass) stays closed at every M in [M0, n^2):
# each row of the 0.7 band (map19 S23 forms, XV7, S1 & D1L, Ch & D2cL, HSL & D2nL, CNT = LOC (n >= 100) & Lemma D3 &
# HSL & Ch & K4 & D2cL & D2nL & D3Lv) is monotone in M and valid for M < n^2 (row notes; Entry Q1 checker report).
# A threshold equal to Mhi + 1 is the "open on the whole band" sentinel and closes nothing.  For n > 478 every type is
# closed on the whole 0.7 band (S30, n0 = 479), so those lines drop out.  New mask = map mask AND (types open on the
# whole 0.7 band).
# usage: reduce_bridge.py band(077|090) in.tsv out.tsv
import sys
R = '/path/to/erdos-708/results/hall_dec3/'
op = {}
for l in open(R + 'below_n0/pilot067/thr070v.tsv'):
    if l.startswith('#'): continue
    p = l.split('\t'); n = int(p[0]); Mhi = int(p[2]); th = [int(x) for x in p[5].split()]
    assert all(t <= Mhi + 1 for t in th)
    op[n] = sum(1 << i for i in range(6) if th[i] > Mhi)
assert min(op) == 15 and max(op) == 478 and len(op) == 464
band, fi, fo = sys.argv[1:4]; t = k = 0
with open(fo, 'w') as g:
    for l in open(fi):
        n, M, m = map(int, l.split()); t += 1
        assert 77 * n * n <= 100 * M < 100 * n * n
        m2 = m & op.get(n, 0)
        if m2: g.write('%d\t%d\t%d\n' % (n, M, m2)); k += 1
print('band %s: %d lines in, %d kept' % (band, t, k))
