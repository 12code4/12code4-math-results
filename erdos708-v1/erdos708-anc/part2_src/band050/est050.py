# band050 pilot statistics (cert2) and runtime estimate [heuristic] (modelled on results/hall_dec3/below_n0/pilot060/est.py).
# band050 copy of band055/est055.py (only the header and the n-bins changed); the X/FAILS check is the one used for the verdict.
# usage: est050.py work050.tsv pilot_sample050.tsv pilot_out050.txt
# Checks that the pilot output keys equal the sample, reports X / FAILS / C > 0 / slowest point, fits log t = a + p log n
# on n >= 100, and estimates the full run in core-seconds two ways (fit; per-25 sample means), with the per-25-block
# wall time on 4 processes x 1.25-1.5 (as pilot060).
import sys, math
import numpy as np
work, samp_f, out_f = sys.argv[1:4]
rows = []
for l in open(out_f):
    f = l.rstrip('\n').split('\t'); n, M, mask = int(f[0]), int(f[1]), int(f[2])
    kv = dict(x.split('=') for x in f[3].split()); t = float(f[4])
    rows.append((n, M, mask, int(kv['X']), int(kv['C']), int(kv['nodes']), t, len(f) > 5))
samp = sorted(tuple(map(int, l.split())) for l in open(samp_f))
print('keys equal to the sample:', sorted((r[0], r[1], r[2]) for r in rows) == samp)
X = sum(r[3] for r in rows); fails = sum(r[7] for r in rows); cpos = sum(r[4] > 0 for r in rows)
mx = max(rows, key=lambda r: r[5] / r[0] ** 2); sl = max(rows, key=lambda r: r[6])
print('%d points over %d n; X=%d FAILS=%d; C>0 at %d; max nodes %.1f n^2 at (%d,%d); slowest %.2f s at (%d,%d); sum %.1f s' % (
    len(rows), len({r[0] for r in rows}), X, fails, cpos, mx[5] / mx[0] ** 2, mx[0], mx[1], sl[6], sl[0], sl[1], sum(r[6] for r in rows)))
for lo, hi in ((15, 99), (100, 199), (200, 299), (300, 349), (350, 399), (400, 449), (450, 499), (500, 549), (550, 599)):
    s = [r for r in rows if lo <= r[0] <= hi]
    if s: print('  n %d-%d: %d pts, mean %.3f s, max %.3f s, max nodes/n^2 %.1f' % (lo, hi, len(s), np.mean([r[6] for r in s]),
                max(r[6] for r in s), max(r[5] / r[0] ** 2 for r in s)))
s = [r for r in rows if r[0] >= 100 and r[6] > 0]
p, a = np.polyfit([math.log(r[0]) for r in s], [math.log(r[6]) for r in s], 1)
cnt = {}
for l in open(work):
    n = int(l.split('\t', 1)[0]); cnt[n] = cnt.get(n, 0) + 1
print('work list: %d points, n in [%d, %d]' % (sum(cnt.values()), min(cnt), max(cnt)))
tot_fit = sum(c * math.exp(a) * n ** p for n, c in cnt.items())
bins = {}
for r in rows: bins.setdefault(r[0] // 25, []).append(r[6])
def mean_at(n):
    k = n // 25
    while k not in bins and k > 0: k -= 1
    return np.mean(bins.get(k, [0.0]))
tot_bin = sum(c * mean_at(n) for n, c in cnt.items())
print('fit t = %.3g n^%.2f (n>=100); core-s: fit %.3g, per-25 means %.3g; wall on 4 procs x1.25-1.5: %.1f-%.1f h (fit), %.1f-%.1f h (means)'
      % (math.exp(a), p, tot_fit, tot_bin, tot_fit / 4 * 1.25 / 3600, tot_fit / 4 * 1.5 / 3600, tot_bin / 4 * 1.25 / 3600, tot_bin / 4 * 1.5 / 3600))
blk = {}
for n, c in cnt.items():
    k = (n - 15) // 25 * 25 + 15; blk[k] = blk.get(k, 0) + c * mean_at(n)
print('per 25-block wall on 4 procs x1.25-1.5 (h, per-25 means): ' + '; '.join('%d %.2f-%.2f' % (k, v / 4 * 1.25 / 3600, v / 4 * 1.5 / 3600) for k, v in sorted(blk.items())))
