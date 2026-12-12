# Split bridge050_OV.tsv (n >= nmin) into PC batches of about TARGET estimated core-seconds each, smallest n first.
# Estimate per line = run050L's mean time at the same (n, mask) (else same n), times SAFETY. Lines stay in list order.
# usage: make_batches050.py bridge050_OV.tsv feas_times_by_nk.json feas_times_by_n.json outdir target_core_s safety
import sys, json, gzip, os
lst, fnk, fn, outd, target, safety = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], float(sys.argv[5]), float(sys.argv[6])
Tm = {tuple(map(int, k.split(','))): v for k, v in json.load(open(fnk)).items()}
T = {int(k): v for k, v in json.load(open(fn)).items()}
def est(n, k):
    s, c = Tm.get((n, k), T[n]); return safety * s / c
os.makedirs(outd, exist_ok=True)
batches, cur, acc = [], [], 0.0
for l in open(lst):
    n, M, k = map(int, l.split())
    cur.append(l); acc += est(n, k)
    if acc >= target: batches.append((cur, acc)); cur, acc = [], 0.0
if cur: batches.append((cur, acc))
with open(os.path.join(outd, 'batches.tsv'), 'w') as g:
    g.write('# batch  lines  n_first  n_last  est_core_s(x%.2f)\n' % safety)
    for i, (b, a) in enumerate(batches):
        name = 'b%03d' % i
        with gzip.GzipFile(os.path.join(outd, name + '.tsv.gz'), 'wb', mtime=0) as z: z.write(''.join(b).encode())
        g.write('%s\t%d\t%s\t%s\t%.0f\n' % (name, len(b), b[0].split()[0], b[-1].split()[0], a))
print(len(batches), 'batches;', sum(len(b) for b, _ in batches), 'lines; est total %.1f core-h' % (sum(a for _, a in batches) / 3600))
