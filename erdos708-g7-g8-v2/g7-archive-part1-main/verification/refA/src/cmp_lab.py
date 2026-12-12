"""refA: compare my ms_search per-M output with the lab's committed table / survivor files (read-only)."""
import sys, re
mine, labtable, labsurv = sys.argv[1], sys.argv[2], sys.argv[3:]
my = {}; mysurv = set()
for line in open(mine):
    t = line.split()
    if t[0] == 'S':
        mysurv.add(tuple(sorted(map(int, t[2:])))); continue
    M = int(t[1])
    if t[2] == 'NOSTRUCT': my[M] = ('NOSTRUCT',); continue
    t2 = [x for x in t if x not in ('SEARCH','SMALLZ','NOSEED')]; d = dict(zip(t2[2::2], t2[3::2]))
    kind = 'NOSEED' if 'NOSEED' in t else 'DONE'
    my[M] = (kind, int(d['C']), int(d['Z']), d.get('cl', '0'), d.get('sm', '0'), d.get('k2p', '0'), d.get('k02', '0'), d.get('surv', '0'), d['seeds'])
lab = {}
for line in open(labtable):
    if line.startswith('#'): continue
    t = line.split(); M = int(t[0]); kind = t[2]
    lab[M] = t
mism = 0
for M in sorted(lab):
    t = lab[M]; m = my.get(M)
    if m is None: print('missing', M); mism += 1; continue
    if t[2] == 'NOSTRUCT':
        ok = m[0] == 'NOSTRUCT'
    elif t[2] == 'NOSEED':
        ok = m[0] == 'NOSEED' and int(t[3]) == m[1] and int(t[4]) == m[2]
    else:
        # M group kind |C| |Z| seeds leaves k2p k02 surv
        seedsok = (t[5] == 'M' and m[8] == '-1') or (t[5] != 'M' and t[5] == m[8])
        ok = m[0] == 'DONE' and int(t[3]) == m[1] and int(t[4]) == m[2] and seedsok and t[6] == m[4] and t[7] == m[5] and t[8] == m[6] and t[9] == m[7]
    if not ok:
        mism += 1; print('MISMATCH', M, t, m)
labs = set()
for f in labsurv:
    for line in open(f):
        t = line.split()
        if t and t[0] == 'SURV':
            nums = []
            for x in t[2:]:
                if x == 'H': break
                nums.append(int(x))
            labs.add(tuple(sorted(nums)))
print('M compared', len(lab), 'mismatches', mism)
print('survivor sets: mine', len(mysurv), 'lab', len(labs), 'equal', mysurv == labs)
