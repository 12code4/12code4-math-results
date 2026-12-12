"""List every K line named by an F or G line at some M in [MLO, MHI] in the final Part A certificates,
as a pseudo-certificate "K <src>:<id> M0 T p e ..." for refg7m_redecide_m2_claude.py, plus a map file.
Usage: python3 list_used_klines.py G7F_RESULTS_DIR OUTDIR [MLO MHI]
F/G sources (as in the integer --check of close119/check_99_124.txt): cheap/{cmpB,prod0,prod1}, close119/{parta,partb,partc};
K-line-only seeds: strip/main, front2/prod."""
import sys, os, gzip, collections, hashlib
R, OUT = sys.argv[1], sys.argv[2]
MLO, MHI = (int(sys.argv[3]), int(sys.argv[4])) if len(sys.argv) > 4 else (99, 124)
FG = ['cheap/cmpB', 'cheap/prod0', 'cheap/prod1', 'close119/parta', 'close119/partb', 'close119/partc']
SEED = ['strip/main', 'front2/prod']
K, src, used = {}, {}, collections.defaultdict(set)
fgcount = collections.Counter()
for pf in FG + SEED:
    fn = os.path.join(R, pf + '.cert.txt.gz')
    for line in gzip.open(fn, 'rt'):
        t = line.split()
        if not t or not line.endswith('\n'):
            continue
        if t[0] == 'K':
            cid = int(t[1]); v = (int(t[2]), int(t[3]), tuple(int(x) for x in t[4:]))
            assert cid not in K or K[cid] == v, (cid, fn)
            if cid not in K:
                K[cid], src[cid] = v, pf
        elif t[0] in 'FG' and pf in FG:
            M = int(t[1])
            if MLO <= M <= MHI:
                used[M].add(int(t[2])); fgcount[(pf, t[0])] += 1
ids = set().union(*used.values()) - {-1}
miss = [i for i in ids if i not in K]
assert not miss, miss[:10]
assert not any(-1 in v for v in used.values()), 'empty core used'
os.makedirs(OUT, exist_ok=True)
bycontent = collections.defaultdict(list)
for i in ids:
    bycontent[K[i]].append(i)
with open(os.path.join(OUT, 'used_ids.txt'), 'w') as f:
    f.write('# id source M0 T core ; M values whose F/G lines name it\n')
    Ms_of = collections.defaultdict(list)
    for M, s in used.items():
        for i in s: Ms_of[i].append(M)
    for i in sorted(ids, key=lambda i: (src[i], i)):
        M0, T, pe = K[i]
        f.write('%d %s %d %d %s ; %s\n' % (i, src[i], M0, T, ' '.join(map(str, pe)), ','.join(map(str, sorted(Ms_of[i])))))
# one pseudo-certificate line per distinct content; key = smallest id with that content
with gzip.open(os.path.join(OUT, 'todo.cert.txt.gz'), 'wt') as f:
    for v, lst in sorted(bycontent.items()):
        M0, T, pe = v
        f.write('K %d %d %d %s\n' % (min(lst), M0, T, ' '.join(map(str, pe))))
print('F/G lines read per (file, kind):', dict(sorted(fgcount.items())))
print('ids used per M:', {M: len(v) for M, v in sorted(used.items())})
print('distinct ids used:', len(ids), 'by source:', dict(sorted(collections.Counter(src[i] for i in ids).items())))
print('distinct contents (M0,T,core):', len(bycontent))
print('by M0:', dict(sorted(collections.Counter(v[0] for v in bycontent).items())))
