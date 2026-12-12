# vvstar: generate the finite certificate for Lemma VV* (note: notes/vvstar-claude-2026-12-04.md, section 3).
#
# R(V) = sum_{ordered pairs v != w in V} 1/lcm(v, w) / sum_{v in V} 1/v   (V an antichain of positive integers).
# A pair {v, w} is S-tight if s(v, w) := (v + w)/gcd(v, w) < S.  Component bound (Lemma 2 of the note):
#   R(V) <= max over components C of the S-tight graph of  R(C) + 2(q - |C|)/S.
# Components of size m are scalings of "connected S-tight shapes": primitive (gcd 1) antichains of size m whose
# S-tight graph is connected.  Every such shape of size m arises from one of size m - 1 by adding x = w*b/a for an
# element w and a reduced tight ratio b/a (a, b >= 2, gcd(a, b) = 1, a + b < S), then normalising (Lemma 3).
# This script enumerates those shapes exactly (integers / Fractions) for (q, S) = (3, 9) and (4, 10) and writes
# them, with R, to results/hall_dec3/vvstar/shapes_q<q>_S<S>.txt.  vvstar_check.py verifies the files independently.
import sys, os
from math import gcd
from fractions import Fraction as F
from functools import reduce

OUT = '/path/to/erdos-708/results/hall_dec3/vvstar'

def lcm(a, b): return a // gcd(a, b) * b

def R(V):
    num = sum(F(2, lcm(V[i], V[j])) for i in range(len(V)) for j in range(i + 1, len(V)))
    return num / sum(F(1, v) for v in V)

def antichain(V):
    return len(set(V)) == len(V) and all(V[j] % V[i] for i in range(len(V)) for j in range(len(V)) if i != j)

def ratios(S):
    return [(a, b) for a in range(2, S) for b in range(2, S) if a != b and a + b < S and gcd(a, b) == 1]

def shapes(q, S):
    rat = ratios(S); sh = {1: {(1,)}}
    for m in range(2, q + 1):
        new = set()
        for W in sh[m - 1]:
            for w in W:
                for a, b in rat:
                    V = [x * a for x in W] + [w * b]
                    g = reduce(gcd, V); V = tuple(sorted(x // g for x in V))
                    if antichain(V): new.add(V)
        sh[m] = new
    return sh

def main(q, S):
    sh = shapes(q, S)
    fn = os.path.join(OUT, 'shapes_q%d_S%d.txt' % (q, S))
    with open(fn, 'w') as f:
        f.write('# connected S-tight shapes, q=%d S=%d; tight reduced ratios b/a (a+b<S): %s\n'
                % (q, S, ' '.join('%d/%d' % (b, a) for a, b in ratios(S))))
        f.write('# line format: m <TAB> shape (comma separated) <TAB> R(shape) as a fraction\n')
        for m in range(2, q + 1):
            for V in sorted(sh[m]):
                f.write('%d\t%s\t%s\n' % (m, ','.join(map(str, V)), R(V)))
    for m in range(2, q + 1):
        best = max(sh[m], key=R)
        print('q=%d S=%d: %d connected shapes of size %d; max R = %s (%.6f) at %s'
              % (q, S, len(sh[m]), m, R(best), float(R(best)), best))
        top = sorted({R(V) for V in sh[m]}, reverse=True)[:5]
        print('    5 largest R values: ' + ', '.join('%s' % r for r in top))
    print('written', fn)

if __name__ == '__main__':
    for q, S in ((3, 9), (4, 10)):
        main(q, S)
