"""check3/spot44.py -- sanity checks on the 4x4 histogram N(d) (3^16 bins):
  (1) reversal symmetry N(d) = N(4-d)  (=> T symmetric), all bins;
  (2) translation invariance N(d o tau) = N(d) for tau = (1,0),(0,1), all bins;
  (3) x<->y transpose invariance, all bins;
  (4) DFS recount (./brute layer) of N(d) for random d with sum 32 and for the extremes.
"""
import subprocess, random, time
import numpy as np

HERE = __file__.rsplit('/', 1)[0] or '.'
V = 16
N = np.fromfile(f'{HERE}/data/N_4x4.bin', dtype=np.uint32)
assert len(N) == 3 ** V
pw = np.array([3 ** s for s in range(V)], dtype=np.int64)
CH = 1 << 22  # process bins in chunks (memory-light)
print('total orientations with all d in {1,2,3}:', int(N.sum(dtype=np.uint64)))
print('max bin:', int(N.max()), ' nonzero bins:', int((N > 0).sum()))
print('(1) N(d)==N(4-d):', bool(np.array_equal(N, N[::-1])))


def perm_check(f):
    newpos = np.array([f(s) for s in range(V)])
    for lo in range(0, 3 ** V, CH):
        i = np.arange(lo, min(lo + CH, 3 ** V), dtype=np.int64)
        j = np.zeros_like(i)
        for s in range(V):
            j += ((i // pw[s]) % 3) * pw[newpos[s]]  # digit of site s moves to site f(s)
        if not np.array_equal(N[lo:lo + len(i)], N[j]):
            return False
    return True


sid = lambda x, y: (x % 4) * 4 + (y % 4)
print('(2) shift e1:', perm_check(lambda s: sid(s // 4 + 1, s % 4)),
      ' shift e2:', perm_check(lambda s: sid(s // 4, s % 4 + 1)))
print('(3) transpose:', perm_check(lambda s: sid(s % 4, s // 4)))

random.seed(20261204)
tests = ['2' * 16, '1' * 8 + '3' * 8, '13' * 8, '3' * 8 + '1' * 8, '1313313113133131']
while len(tests) < 25:
    d = [random.choice('123') for _ in range(V)]
    if sum(map(int, d)) == 32:
        tests.append(''.join(d))
ok = True
for d in tests:
    i = sum((int(c) - 1) * 3 ** s for s, c in enumerate(d))
    t0 = time.time()
    b = int(subprocess.check_output([f'{HERE}/brute', 'layer', '4', '4', d]).decode())
    good = b == int(N[i]); ok &= good
    print(f'  d={d}  N={int(N[i])}  dfs={b}  {"OK" if good else "MISMATCH"} ({time.time()-t0:.1f}s)')
print('(4) DFS spot checks:', 'ALL OK' if ok else 'FAILURE')
