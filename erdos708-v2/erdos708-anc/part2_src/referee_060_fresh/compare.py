# Fresh referee: compare fcheck.c output with the stored cert.c outputs of the 0.6 run, point by point.
# Compared: G, small, big, Etot (data), CNT node count, total number of non-(S) checks (= cert.c's F + C), X.
# usage: python3 compare.py RUNDIR fcheck_out [fcheck_out ...]
import sys, glob
rd = sys.argv[1]
want = {}
for f in glob.glob(rd + '/n*_o?.txt'):
    for line in open(f):
        t = line.split('\t'); kv = dict(x.split('=') for x in t[3].split())
        want[(int(t[0]), int(t[1]), int(t[2]))] = kv
tot = mism = X = Xall = 0; allpts = 0; bits_fail = [0] * 6; slow = []
for fn in sys.argv[2:]:
    for line in open(fn):
        t = line.rstrip('\n').split('\t'); key = (int(t[0]), int(t[1]), int(t[2]))
        mine = dict(x.split('=') for x in t[3].split())
        per = [tuple(map(int, x.split('/'))) for x in t[4].split()]
        nonS = sum(p[1] for p in per); myX = sum(p[2] for p in per); nodes = per[5][0]
        kv = want[key]; tot += 1
        diffs = [k for k in ('G', 'small', 'big', 'Etot') if mine[k] != kv[k]]
        if (key[2] & 32) and nodes != int(kv['nodes']): diffs.append('nodes %d vs %s' % (nodes, kv['nodes']))
        if nonS != int(kv['F']) + int(kv['C']) + int(kv['X']): diffs.append('nonS %d vs F+C %d' % (nonS, int(kv['F']) + int(kv['C'])))
        if myX: X += 1; diffs.append('X=%d' % myX)
        if len(t) > 7 and t[6].startswith('all:'):
            allpts += 1; b = list(map(int, t[6][4:].split(',')))
            for i in range(6):
                if b[i]: bits_fail[i] += 1
            if any(b): Xall += 1
        slow.append((float(t[-1]), key))
        if diffs: mism += 1; print('MISMATCH', key, diffs)
print('points compared %d, mismatches %d, points with X in own check (list mask) %d' % (tot, mism, X))
print('own check with mask 63 run on %d points: points with some X %d; per bit (X6,XV,D1,D2c,D2n,CNT) %s' % (allpts, Xall, bits_fail))
slow.sort(reverse=True); print('slowest own:', slow[:3])
