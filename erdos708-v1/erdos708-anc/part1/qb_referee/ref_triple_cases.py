"""Referee (second pass): case infima of Lemma 4.5' (constant 7/3). For each medium triple x<y<z<2x,
T/n = Y*S with S = sum 1/x - sum 1/lcm, Y in [z, 2x). Case (1) needs Y < 5x/4, other cases see Y >= 5x/4
for case (2) ; cases (3)-(5) any Y. Infimum at least admissible Y. Exact Fractions."""
import sys
from math import gcd
from fractions import Fraction as F
Z = int(sys.argv[1]) if len(sys.argv) > 1 else 150
lcm = lambda a, b: a*b//gcd(a, b)
best = {}
def upd(k, v, t):
    if k not in best or v < best[k][0]: best[k] = (v, t)
for z in range(3, Z+1):
    for x in range(z//2+1, z-1):
        for y in range(x+1, z):
            S = F(1,x)+F(1,y)+F(1,z)-F(1,lcm(x,y))-F(1,lcm(x,z))-F(1,lcm(y,z))
            jxy, jxz, jyz = lcm(x,y)//y, lcm(x,z)//z, lcm(y,z)//z
            ex = [p for p, j in (('xy', jxy), ('xz', jxz), ('yz', jyz)) if j == 2]
            assert len(ex) <= 1
            if ex: upd('(%s) exc %s' % ({'xy':3,'yz':4,'xz':5}[ex[0]], ex[0]), z*S, (x,y,z)); continue
            if 5*x > 4*z: upd('(1)', z*S, (x,y,z))     # Y in [z, 5x/4): inf at Y=z
            Y = max(F(z), F(5*x, 4))                    # case (2): Y >= 5x/4
            if Y < 2*x:
                three = [p for p, j in (('xy', jxy), ('xz', jxz), ('yz', jyz)) if j == 3]
                k = {0: '(2a)', 1: '(2b)', 2: '(2g)', 3: '(2d)'}[len(three)] + ' ' + ','.join(three)
                upd(k, Y*S, (x,y,z))
for k in sorted(best): print(k, best[k][0], float(best[k][0]), best[k][1])
print('overall min', min(v[0] for v in best.values()))
