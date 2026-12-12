import json, random
from fractions import Fraction as Fr
from fast import geo, slot
import fast
certs = {c['d']: c for c in json.load(open('/home/user/math-lab/problems/polycubes/results/certs-d2-6.json'))}
counts = {2: [1,2,6,19,63,216,760,2725,9910,36446], 3: [1,3,15,86,534,3481,23502,162913], 4: [1,4,28,234,2162,21272,218740]}
for d, a in counts.items():
    c = certs[d]; q = Fr(c['q']); B = Fr(c['B']); x = Fr(c['x'])
    L, n, neg, perpm = geo(d, 'A')
    tot = Fr(0)
    for m in range(1 << n):
        prod = Fr(1); E = 0
        for i in range(n):
            if m >> i & 1:
                prod *= B*q**bin(slot(n, neg, perpm, i, None, E)).count('1'); E |= 1 << i
        tot += prod
    T = x*tot
    worst = max(Fr(a[k])/(T*x**-(k+1)) for k in range(len(a)))
    print(f"d={d}: T_root(x) <= {float(T):.6g}; max_n a(n)/(T x^-n) = {float(worst):.3e}; all ok: {worst <= 1}")
    for k in [len(a)-1]:
        nn = k+1; print(f"    n={nn}: a={a[k]}, bound={float(T*x**-nn):.4g}")
# third order check (random permutation) for d=4
random.seed(1)
c = certs[4]
for trial in range(3):
    perm = list(range(8)); random.shuffle(perm)
    base = fast.dirs_order(4, 'A'); order = [base[i] for i in perm]
    fast.dirs_order = lambda d, kind, order=order: order
    out = fast.run(c, 'rand%d' % trial)
