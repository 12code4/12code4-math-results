"""Validation suite for check2 (run: python3 validate.py)."""
import random, time
from fractions import Fraction as F
import numpy as np
from brute import brute
from exactref import exact_fast, exact_closed_form
from fastcheck import bound

random.seed(20261208)
t0 = time.time()

# (a) brute force (open-bit enumeration, exact tail) vs exact fast algorithm, k <= 5, random rational h
n = 0
for k in [1, 2, 3, 4, 5]:
    for trial in range(8 if k < 5 else 4):
        p = F(random.randint(1, 15), 16) if trial % 2 == 0 else F(random.randint(1, 65535), 65536)
        h = [F(random.randint(-50, 50), random.randint(1, 9)) for _ in range(1 << (k - 1))]
        ef = exact_fast(h, k, p)
        for s in range(1 << (k - 1)):
            assert brute(h, k, p, s) == ef[s], (k, p, s)
            n += 1
print(f'(a) brute force == exact fast algorithm on {n} (k,p,h,s) cases, k<=5')

# (b) int64 directed-rounding bounds bracket the exact value, and the closed form agrees, k <= 10
n = 0; maxgap = 0
for k in range(1, 11):
    for trial in range(3):
        m = 16
        a = random.randint(1 << (m - 2), (1 << m) - 1)   # p >= 1/4 keeps 2(1-p)/p small (overflow is asserted anyway)
        sc = 20
        H = np.array([random.randint(-(1 << 24), 1 << 21) for _ in range(1 << (k - 1))], dtype=np.int32)
        p = F(a, 1 << m)
        h = [F(int(x), 1 << sc) for x in H]
        ef = exact_fast(h, k, p)
        exD = [ef[s] - h[s] for s in range(1 << (k - 1))]
        for e in (18, 4):
            S = sc + e
            up = bound(H, k, a, m, sc, e, up=True)
            lo = bound(H, k, a, m, sc, e, up=False)
            for s in range(1 << (k - 1)):
                assert F(int(lo[s]), 1 << S) <= exD[s] <= F(int(up[s]), 1 << S), (k, a, s, e)
                maxgap = max(maxgap, int(up[s]) - int(lo[s]))
                n += 1
        best, Den, arg = exact_closed_form(H, k, a, m, sc)
        assert F(best, Den) == max(exD), (k, a)
        assert arg == [s for s in range(1 << (k - 1)) if exD[s] == max(exD)]
print(f'(b) lo <= exact <= up on {n} cases (k<=10, S=38 and S=24); max (up-lo) = {maxgap} ulps; '
      f'closed form == exact max for every instance')
print(f'total {time.time() - t0:.1f}s')
