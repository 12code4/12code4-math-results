"""Sample test of the strip bound (Lemma PD with free prime pieces) at one M; certifies nothing.

  python3 src/g7f_strip_sample.py M NSAMPLE SEED P0 [P0 ...]

For random maximal residue vectors v, strip the primes p >= P0 (k_L units), compute
max_hcap of the remaining core exactly (g7f_window --max), and report how often
core + k_L <= 9 (then Lemma PD certifies v).
"""
import sys, time, random
import g7f_lcm as g

M, n, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
P0s = [int(x) for x in sys.argv[4:]]
sets, census = g.residue(M, ['--keepS'])
primes = sorted({p for A in sets for a in A for p in g.factor(a)})
d = set(g.vec_of(A, primes) for A in sets)
del sets
mx = g.maximal(d)
rng = random.Random(seed)
smp = rng.sample(mx, min(n, len(mx)))
import subprocess, os
w = subprocess.Popen([os.path.join(g.HERE, 'g7f_window'), '9', '--max'], stdin=subprocess.PIPE,
                     stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True, bufsize=1)
memo = {}
def hmax(core):
    if core not in memo:
        w.stdin.write('D %d %s\n' % (M, ' '.join('%d %d' % (p, e) for p, e in zip(primes, core) if e)))
        w.stdin.flush()
        out = w.stdout.readline().split()
        memo[core] = int(out[out.index('max_hcap') + 1]) if any(core) else 0
    return memo[core]
for P0 in P0s:
    t = time.time(); good = 0; hist = {}
    for v in smp:
        core = tuple(e if p < P0 else 0 for p, e in zip(primes, v))
        kL = sum(e for p, e in zip(primes, v) if p >= P0)
        b = hmax(core) + kL
        hist[b] = hist.get(b, 0) + 1
        good += b <= 9
    print('M %d P0 %d sample %d strip-certified %d hist %s cores %d time %.1f' % (M, P0, len(smp), good, sorted(hist.items()), len(memo), time.time() - t), flush=True)
