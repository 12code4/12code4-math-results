# Referee (2026-12-09): pick a seeded random sample of bridge output lines from every batch (all four machine folders),
# write the sample work list and the expected lines; after the rerun, compare full lines except the timing field.
# usage: python3 -I resample_ref.py pick RESULTS_DIR PER_BATCH SEED OUTDIR      -> OUTDIR/sample.tsv, OUTDIR/expected.tsv
#        python3 -I resample_ref.py cmp OUTDIR rerun_out1 [rerun_out2 ...]
import sys, gzip, glob, os, random
if sys.argv[1] == 'pick':
    R, per, seed, od = sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
    rng = random.Random(seed); exp = []; est = 0.0
    for i in range(71):
        b = 'b%03d' % i
        dirs = [d for d in ('cloud', 'cloud2', 'cloud3', 'pc') if os.path.isdir(f'{R}/{d}/{b}')]
        assert len(dirs) == 1, (b, dirs)
        lines = []
        for fn in sorted(glob.glob(f'{R}/{dirs[0]}/{b}/o*.txt.gz')):
            lines += [(dirs[0], l.rstrip('\n')) for l in gzip.open(fn, 'rt')]
        pick = rng.sample(lines, min(per, len(lines)))
        # also the slowest line of the batch (hardest cell), and its first and last cell
        slow = max(lines, key=lambda t: float(t[1].split('\t')[4]))
        def key(t): f = t[1].split('\t'); return (int(f[0]), int(f[1]))
        pick += [slow, min(lines, key=key), max(lines, key=key)]
        seen = set()
        for d, l in pick:
            k = tuple(l.split('\t')[:3])
            if k in seen: continue
            seen.add(k); exp.append((b, d, l)); est += float(l.split('\t')[4])
    os.makedirs(od, exist_ok=True)
    with open(f'{od}/sample.tsv', 'w') as f:
        for b, d, l in exp: f.write('\t'.join(l.split('\t')[:3]) + '\n')
    with open(f'{od}/expected.tsv', 'w') as f:
        for b, d, l in exp: f.write(f'{b}\t{d}\t{l}\n')
    print('sample cells', len(exp), 'estimated core-s (recorded times)', round(est))
else:
    od = sys.argv[2]
    exp = {}
    for l in open(f'{od}/expected.tsv'):
        b, d, rest = l.rstrip('\n').split('\t', 2); f = rest.split('\t')
        exp[tuple(f[:3])] = (b, d, '\t'.join(f[:4]))
    got = {}
    for fn in sys.argv[3:]:
        for l in open(fn):
            f = l.rstrip('\n').split('\t'); got[tuple(f[:3])] = '\t'.join(f[:4]) + ('\tEXTRA' if len(f) > 5 else '')
    mism = [(k, exp[k], got.get(k)) for k in exp if got.get(k) != exp[k][2]]
    bym = {}
    for k, (b, d, l) in exp.items(): bym.setdefault(d, [0, 0])[0] += 1
    for k, e, g in mism: bym[e[1]][1] += 1
    print('expected', len(exp), 'rerun lines', len(got), 'mismatches', len(mism), 'by folder [cells, mismatches]:', bym)
    print('batches covered:', len(set(v[0] for v in exp.values())))
    for m in mism[:10]: print('MISMATCH', m)
