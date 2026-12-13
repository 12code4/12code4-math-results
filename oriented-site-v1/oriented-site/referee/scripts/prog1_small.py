"""Check that program 1's certify() returns a true upper bound on max_s(Th-h)*2^20, k=2..8."""
import sys, random
import numpy as np
sys.path.insert(0, '/home/user/math-lab/problems/oriented-percolation/src')
from edge_chain import certify
from geo_brute import Th_geo
random.seed(99); n = 0; bad = 0
for k in range(2, 9):
    for t in range(5):
        a = random.randint(1 << 14, (1 << 16) - 1); p = a / 65536
        h = np.array([random.uniform(-5, 5) for _ in range(1 << (k - 1))])
        D, H = certify(h, k, a, 16, scale_bits=20)
        hh = H / 2 ** 20
        true = max(Th_geo(hh, k, p, s) - hh[s] for s in range(1 << (k - 1)))
        n += 1
        if true * 2 ** 20 > D + 1e-6: bad += 1; print('FAIL', k, a, true * 2**20, D)
print(f'program-1 bound >= true max in {n-bad}/{n} cases')
