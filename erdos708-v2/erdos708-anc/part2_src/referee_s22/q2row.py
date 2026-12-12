# Referee: row D2k3 = Prop D' with (q,e_x)=(2,3) at c=1/2, (C1) without the b*>=1/2 gate (swapped replacement order).
import sys; sys.path.insert(0, '.')
from fractions import Fraction as F
import myD
def ok(n, T, lam, mode):
    C1, C2, d = myD.evalrow(2, 3, '1/2', n, T, lam, mode)
    return d['sup'] < 1 and C2, d
n0, T0 = 39361, F(249, 100)
p, d = ok(n0, T0, 0, 'up')
print('pass at n0 (certified):', p, ' a1>0', d['a1'] > 0, 'a2>0', d['a2'] > 0, 'b*', d['bs'], float(d['bs']), 't*', float(d['ts']))
print('pass at n0+1, 2n0, 10n0, 63n0, 10^4 n0:', all(ok(m, T0, 0, 'up')[0] for m in (n0 + 1, 2 * n0, 10 * n0, 63 * n0, 10**4 * n0)))
G = [F(i, 100) for i in range(150, 601)]; L = [F(i, 4) for i in range(5)]
nf = sum(1 for T in G for l in L if ok(n0 - 1, T, l, 'lo')[0])
print('grid points (T in [1.5,6], 5 lam) not certified-failing at n0-1:', nf, 'of', len(G) * len(L))
