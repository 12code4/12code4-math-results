"""Measure the lcm/maximal-vector reduction at one M (notes/g7-range440-2026-11-claude.md §3).

  python3 src/g7f_lcm_sample.py M NSAMPLE SEED [--T 9]

Prints |R(M)|, distinct products, divisibility-maximal products, and the stage-2 time of NSAMPLE
random maximal vectors (g7f_window T, demand mode).  Sampling only: certifies nothing by itself.
"""
import sys, time, random
import g7f_lcm as g

M, n, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
T = int(sys.argv[sys.argv.index('--T') + 1]) if '--T' in sys.argv else 9
t0 = time.time()
sets, census = g.residue(M, ['--keepS'])
t1 = time.time()
primes = sorted({p for A in sets for a in A for p in g.factor(a)})
d = set(g.vec_of(A, primes) for A in sets)
del sets
mx = g.maximal(d)
t2 = time.time()
print(census)
print('M %d distinctP %d maximalP %d stage1 %.1f prep %.1f' % (M, len(d), len(mx), t1 - t0, t2 - t1), flush=True)
rng = random.Random(seed)
smp = rng.sample(mx, min(n, len(mx)))
w = g.Win(T)
ts, sts = [], {}
for v in smp:
    a = time.time()
    st, nd, out = w.check(M, primes, v)
    ts.append(time.time() - a)
    sts[st] = sts.get(st, 0) + 1
    if st != 'OK':
        print('NONOK', ' '.join(out), flush=True)
w.close()
ts.sort()
k = len(ts)
print('sample %d %s mean %.4f median %.4f p90 %.4f max %.4f est_stage2 %.0f s' % (
    k, sts, sum(ts) / k, ts[k // 2], ts[int(0.9 * k)], ts[-1], sum(ts) / k * len(mx)))
