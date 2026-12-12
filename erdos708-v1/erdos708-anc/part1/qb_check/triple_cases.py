#!/usr/bin/env python3
"""Lemma 4.5' case table (note Section 4), own code, exact Fractions.
For a triple x < y < z < 2x, the admissible Y are [z, 2x) (Y/2 < x and z <= Y) and T/n = Y*S(x,y,z) with
S = 1/x + 1/y + 1/z - sum 1/lcm > 0, so each case's infimum is at its least admissible Y.
Cases: exceptional pair (ratio 3/2): (3) xy, (4) yz, (5) xz (Y in [z, 2x), least Y = z).
No exceptional pair: (1) x > 4Y/5, i.e. Y in [z, min(2x, 5x/4)): nonempty iff z < 5x/4, least Y = z;
                     (2) x <= 4Y/5, i.e. Y in [max(z, 5x/4), 2x), least Y = max(z, 5x/4);
                     (2) split by the pairs with j = lcm/larger = 3 (ratio 4/3 or 5/3):
                     2a none, 2b-xy / 2b-xz / 2b-yz exactly one, 2g-{xy,yz} / 2g-{xy,xz} / 2g-{xz,yz} two, 2d three.
Usage: python3 -I triple_cases.py ZMAX"""
import sys
from fractions import Fraction as F
from math import gcd


def lcm(a, b):
    return a * b // gcd(a, b)


ZMAX = int(sys.argv[1])
best = {}
proved = {'1': F(12, 5), '2a': F(5, 2), '2b-xy': F(29, 12), '2b-xz': F(29, 12), '2b-yz': F(29, 12),
          '2g-xy,yz': F(29, 9), '2g-xy,xz': F(35, 12), '2g-xz,yz': F(3), '2d': None,
          '3': F(7, 3), '4': F(8, 3), '5': F(7, 3)}
claimed = {'1': F(99, 35), '2a': F(67, 24), '2b-xy': F(41, 15), '2b-xz': F(57, 20), '2b-yz': F(47, 15),
           '2g-xy,yz': F(29, 9), '2g-xy,xz': F(35, 12), '2g-xz,yz': F(3), '3': F(25, 9), '4': F(19, 6), '5': F(21, 8)}
count = 0


def upd(case, val, trip):
    if case not in best or val < best[case][0]:
        best[case] = (val, trip)


for z in range(3, ZMAX + 1):
    for x in range(z // 2 + 1, z - 1):
        for y in range(x + 1, z):
            count += 1
            lxy, lxz, lyz = lcm(x, y), lcm(x, z), lcm(y, z)
            S = F(1, x) + F(1, y) + F(1, z) - F(1, lxy) - F(1, lxz) - F(1, lyz)
            ex = [nm for nm, s, t in (('xy', x, y), ('yz', y, z), ('xz', x, z)) if 2 * t == 3 * s]
            assert len(ex) <= 1
            if ex:
                upd({'xy': '3', 'yz': '4', 'xz': '5'}[ex[0]], z * S, (x, y, z))
                continue
            if 4 * z < 5 * x:
                upd('1', z * S, (x, y, z))
            Yl = max(F(z), F(5 * x, 4))
            j3 = [nm for nm, l, t in (('xy', lxy, y), ('xz', lxz, z), ('yz', lyz, z)) if l == 3 * t]
            if len(j3) == 0:
                c = '2a'
            elif len(j3) == 1:
                c = '2b-' + j3[0]
            elif len(j3) == 2:
                c = '2g-' + ','.join(sorted(j3, key=lambda s: ['xy', 'xz', 'yz'].index(s)))
                c = {'2g-xy,yz': '2g-xy,yz', '2g-xy,xz': '2g-xy,xz', '2g-xz,yz': '2g-xz,yz'}[c]
            else:
                c = '2d'
            upd(c, Yl * S, (x, y, z))
print(f"all {count} triples x<y<z<2x with z <= {ZMAX}")
order = ['1', '2a', '2b-xy', '2b-xz', '2b-yz', '2g-xy,yz', '2g-xy,xz', '2g-xz,yz', '2d', '3', '4', '5']
ok = True
for c in order:
    if c not in best:
        print(f"case {c}: no triple"); continue
    v, t = best[c]
    pb = proved.get(c); cl = claimed.get(c)
    good = pb is None or v >= pb
    ok &= good
    print(f"case {c:9s}: inf = {str(v):8s} = {float(v):.5f} at {t};  proved bound {pb}  {'OK' if good else 'VIOLATED'};"
          f"  note's claim {cl}: {"agrees" if cl == v else "differs (see 2b note)"}")
allmin = min(best.values())
print(f"overall infimum {allmin[0]} = {float(allmin[0]):.5f} at {allmin[1]}; all proved bounds respected: {ok}")
