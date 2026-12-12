# Fresh referee (2026-12-04): independent read of the c = 0.6 run outputs against work060y.tsv.
# usage: python3 outcheck.py WORKLIST RUNDIR
import sys, glob, os, re, collections
wl, rd = sys.argv[1], sys.argv[2]
want = collections.Counter()
for line in open(wl):
    n, M, m = map(int, line.split()); want[(n, M, m)] += 1
got = collections.Counter(); bad = []; slow = []
files = sorted(glob.glob(os.path.join(rd, 'n*_o?.txt')))
for f in files:
    for line in open(f):
        p = line.rstrip('\n').split('\t')
        n, M, m = int(p[0]), int(p[1]), int(p[2])
        kv = dict(x.split('=') for x in p[3].split())
        got[(n, M, m)] += 1
        if kv['X'] != '0' or len(p) > 5 or 'FAILS' in line: bad.append(line[:200])
        slow.append((float(p[4]), n, M, m, int(kv['nodes'])))
errs = [f for f in glob.glob(os.path.join(rd, 'n*_o?.err')) if os.path.getsize(f)]
print('files', len(files), 'lines', sum(got.values()), 'list', sum(want.values()))
print('keys equal (multiset):', got == want, '| dup keys in output:', sum(1 for k in got if got[k] > 1),
      '| dup in list:', sum(1 for k in want if want[k] > 1))
print('non-X0 or FAILS lines:', len(bad), '| nonempty .err:', len(errs))
print('ns:', min(k[0] for k in want), max(k[0] for k in want))
slow.sort(reverse=True)
print('slowest 15 (s, n, M, mask, nodes):')
for t in slow[:15]: print('  ', t)
