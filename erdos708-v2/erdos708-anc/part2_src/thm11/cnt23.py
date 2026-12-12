# hall14: counting conditions at c = 2/3 exactly, with the 'ratio' condition (3M >= 2n(n+1)) left out, to cover every
# c in (2/3, 0.67) at once (all conditions increasing in M); ratio is then the separate condition n >= 2/(3c-2).
import sys, math
from fractions import Fraction as F
sys.dont_write_bytecode = True
import cnt11, m3gen
c = F(2, 3); A = 12
B, m1 = m3gen.setup(c, A); Dm = (m1 - 1) * m1 // 2
a = 2 * c - 1; nt = max(1, math.ceil((2 * Dm + 1) / (2 * a)))
while a * nt * nt - (2 * Dm + 1) * nt - (Dm - 1) * (Dm + 2) < 0: nt += 1
lastc = None
for n in range(2, nt + 1):
    d, M, _ = cnt11.cheap11(n, c, A); del d['ratio']
    if not all(d.values()): lastc = n
print('c 2/3 (ratio excluded) Aall', A, 'm1', m1, 'Dmax', Dm, '| cheap last fail', lastc, '| pair tail nt', nt,
      '| m3 at nt, nt+1, 63511230:', [m3gen.m3(x, c, A) is None for x in (nt, nt + 1, 63511230)])
