"""refA: per-M compare (beta, |C|, |Z|, seeds, cliques, survivors) with lab r48 files (read-only)."""
import sys
def parse_mine(f):
    d = {}
    for line in open(f):
        t = line.split()
        if t[0] != 'M': continue
        M = int(t[1])
        if t[2] == 'NOSTRUCT': continue
        t2 = [x for x in t if x not in ('SEARCH', 'SMALLZ', 'NOSEED')]
        k = dict(zip(t2[2::2], t2[3::2]))
        d[M] = (k['beta'], k['C'], k['Z'], k['seeds'], k.get('sm', '0'), k.get('surv', '0'))
    return d
def parse_r48(fs):
    d = {}
    for f in fs:
        for line in open(f):
            t = line.split('|')[0].split()
            if not t or t[0] != 'M': continue
            M = int(t[1]); k = dict(zip(t[2::2], t[3::2]))
            # r48 prints 'SEARCH'/'SMALLZ'/'NOSEED' token after seeds
            t2 = [x for x in t if x not in ('SEARCH', 'SMALLZ', 'NOSEED')]
            k = dict(zip(t2[2::2], t2[3::2]))
            d[M] = (k['beta'], k['C'], k['Z'], k['seeds'], k.get('cl_sm', '0'), k.get('surv', '0'))
    return d
a = parse_mine(sys.argv[1]); b = parse_r48(sys.argv[2:])
mis = [M for M in sorted(set(a) | set(b)) if a.get(M) != b.get(M)]
print('mine', len(a), 'r48', len(b), 'mismatches', len(mis), mis[:10])
for M in mis[:5]: print(M, a.get(M), b.get(M))
