"""check3/certify.py -- exact certification from data/Tv_exact.txt.

1. Recomputes (Tv)(a) in pure Python ints directly from N_4x4.bin for a sample of
   states (all 17 sectors represented) to check the C __int128 arithmetic.
2. R = max over ALL 2^16 states a of (Tv)(a)/v(a), as an exact Fraction.
   Collatz-Wielandt: rho(T) <= R for T >= 0 and v > 0.
   Also the exact lower bound max_k min_{a in sector k} (Tv)(a)/v(a) <= rho.
3. D = smallest multiple of 1e-10 with D^16 >= R (checked exactly), so W <= rho^(1/16) <= D.
"""
import random
from fractions import Fraction
from decimal import Decimal, getcontext
import numpy as np

HERE = __file__.rsplit('/', 1)[0] or '.'
V = 16
rows = []
with open(f'{HERE}/data/Tv_exact.txt') as f:
    for line in f:
        a, v, tv = line.split()
        rows.append((int(a), int(v), int(tv)))
assert len(rows) == 1 << V and all(r[0] == i for i, r in enumerate(rows))
assert all(v > 0 for _, v, _ in rows)
vv = [r[1] for r in rows]

# 1. independent recomputation of sample rows
N = np.fromfile(f'{HERE}/data/N_4x4.bin', dtype=np.uint32)
B3 = [sum(3 ** s for s in range(V) if a >> s & 1) for a in range(1 << V)]
C = (3 ** V - 1) // 2
random.seed(7)
sample = [0, (1 << V) - 1] + random.sample(range(1 << V), 30)
for a in sample:
    tv = sum(int(N[C - B3[a] + B3[b]]) * vv[b] for b in range(1 << V))  # all b, no sector assumption
    assert tv == rows[a][2], a
print(f'Python recomputation of (Tv)(a) over all b for {len(sample)} states: match')

# 2. exact max ratio
best = max(rows, key=lambda r: Fraction(r[2], r[1]))
R = Fraction(best[2], best[1])
lo_by_k = {}
for a, v, tv in rows:
    k = bin(a).count('1'); q = Fraction(tv, v)
    if k not in lo_by_k or q < lo_by_k[k]:
        lo_by_k[k] = q
Lb = max(lo_by_k.values())
getcontext().prec = 40
print('argmax state a =', best[0], ' popcount', bin(best[0]).count('1'))
print('R = max_a (Tv)(a)/v(a) =', f'{R.numerator}/{R.denominator}')
print('R ~', Decimal(R.numerator) / Decimal(R.denominator))
print('exact lower bound on rho (max_k min ratio) ~', Decimal(Lb.numerator) / Decimal(Lb.denominator))
print('relative gap (R-L)/L ~', float((R - Lb) / Lb))

# 3. D
r16 = Decimal(R.numerator) / Decimal(R.denominator)
est = r16 ** (Decimal(1) / 16)
D = int((est * 10 ** 10).to_integral_value()) - 2
while Fraction(D, 10 ** 10) ** 16 < R:
    D += 1
assert Fraction(D, 10 ** 10) ** 16 >= R and Fraction(D - 1, 10 ** 10) ** 16 < R
print('rho^(1/16) ~', est)
print(f'D = {D // 10**10}.{D % 10**10:010d}   (exact: D^16 >= R and (D-1e-10)^16 < R)')
Lroot = (Decimal(Lb.numerator) / Decimal(Lb.denominator)) ** (Decimal(1) / 16)
print('rho^(1/16) lower bound ~', Lroot)
