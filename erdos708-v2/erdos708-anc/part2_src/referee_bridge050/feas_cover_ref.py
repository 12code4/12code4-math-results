# Referee (2026-12-09): do the v1 strip runs cover every GS-feasible open cell of n^2/2 <= M < 0.55n^2, 15 <= n <= 495?
# Own feasibility test (Omega>=3, P+<=2n-2; checked against the literal definition in enum_ref.py), thresholds thr050 +
# lever cntlev (n>=400). Reads the raw v1 outputs: pilot050/n200/n200_out.txt (n<=200, work050) and
# pilot050/run050L/*_o*.txt (201..495, work050L). Checks: keys == my open feasible cells (as multisets), X=0, no FAILS.
# Usage: python3 -I feas_cover_ref.py thr050.tsv cntlev.tsv pilot050_dir
import sys, glob, collections, re
thrf, levf, pdir = sys.argv[1:4]
def cf(a, b): return -(-a // b)
TH = {}
for l in open(thrf):
    if l.startswith('#'): continue
    f = l.split('\t'); TH[int(f[0])] = [int(x) for x in f[5].split()]
LEV = {int(l.split('\t')[0]): int(l.split('\t')[1]) for l in open(levf)}
N = cf(11 * 500 * 500, 20) + 5
spf = list(range(N + 1))
for p in range(2, int(N ** .5) + 1):
    if spf[p] == p:
        for q in range(p * p, N + 1, p):
            if spf[q] == q: spf[q] = p
def om_gpf(x):
    k = 0; g = 1
    while x > 1: p = spf[x]; x //= p; k += 1; g = max(g, p)
    return k, g
want_small = collections.Counter(); want_big = collections.Counter()
for n in range(15, 496):
    r = 2 * n - 2; th = TH[n]
    for M in range(cf(n * n, 2), cf(11 * n * n, 20)):
        k, g = om_gpf(M)
        if not (k >= 3 and g <= r): continue
        mask = sum(1 << b for b in range(5) if M < th[b])
        if n <= 200:   # v1 used work050 (no lever) for n <= 200; lever only matters from 415
            if M < th[5]: mask |= 32
            if mask: want_small[(n, M, mask)] += 1
        else:
            if M < min(th[5], LEV.get(n, 10 ** 18)): mask |= 32
            if mask: want_big[(n, M, mask)] += 1
def read(files):
    got = collections.Counter(); bad = 0; fails = 0; xpos = []
    for fn in files:
        for l in open(fn):
            if not l[0].isdigit(): continue
            f = l.rstrip('\n').split('\t')
            key = (int(f[0]), int(f[1]), int(f[2])); got[key] += 1
            m = re.search(r' X=(\d+) ', f[3])
            if not m: bad += 1; continue
            if int(m.group(1)) > 0: xpos.append(key)
            if 'FAILS' in l: fails += 1
    return got, bad, fails, xpos
gs, b1, f1, x1 = read([pdir + '/n200/n200_out.txt'])
print('n<=200: wanted', sum(want_small.values()), 'got', sum(gs.values()), 'equal multiset:', gs == want_small,
      'unparsed', b1, 'FAILS lines', f1, 'X>0 at', x1)
files = sorted(glob.glob(pdir + '/run050L/n*_o*.txt'))
gb, b2, f2, x2 = read(files)
print('201..495: files', len(files), 'wanted', sum(want_big.values()), 'got', sum(gb.values()), 'equal multiset:', gb == want_big,
      'unparsed', b2, 'FAILS lines', f2, 'X>0 at', x2[:10])
miss = want_big - gb; extra = gb - want_big
print('missing', len(miss), list(miss)[:5], 'extra', len(extra), list(extra)[:5])
