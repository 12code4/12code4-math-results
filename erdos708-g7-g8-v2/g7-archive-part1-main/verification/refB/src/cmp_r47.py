"""refB: compare refB per-type type-DP output (one file per c) with R47's per-type file (sections ended by SUMMARY).
Usage: python3 cmp_r47.py R47FILE.gz MYPREFIX   (MYPREFIX + '%d.txt' % c)"""
import gzip, sys
r47, pre = sys.argv[1], sys.argv[2]
secs, cur = [], []
for ln in gzip.open(r47, 'rt'):
    if ln.startswith('# SUMMARY'):
        secs.append(cur); cur = []
    elif not ln.startswith('#') and ln.strip():
        cur.append(ln.split())
tot = mism = 0
for c, sec in enumerate(secs):
    mine = [l.split() for l in open(pre + '%d.txt' % c) if not l.startswith('#')]
    m = sum(1 for a, b in zip(sec, mine) if a != b)
    h0m = sum(1 for a, b in zip(sec, mine) if a[2] != b[2])
    print('c %d: r47 %d lines, refB %d lines, line mismatches %d (stage-0 H mismatches %d)' % (c, len(sec), len(mine), m + abs(len(sec) - len(mine)), h0m))
    for a, b in list((a, b) for a, b in zip(sec, mine) if a != b)[:5]:
        print('   r47', a, 'refB', b)
    tot += len(sec); mism += m + abs(len(sec) - len(mine))
print('# total %d types, mismatches %d' % (tot, mism))
