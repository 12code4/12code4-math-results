# lower060: certificate for Lemma VVs (spread-dependent V-V constant) and Lemma VV3 (pair sum minus triple term), q = 3.
# Generates every connected S-tight primitive 3-shape (S = 50) by tight extension (Lemma 3 of the vvstar note) and
# writes, per shape, sigma = max(W) * sum 1/w, R = sum_{ordered pairs} 1/lcm / sum 1/w, R2 = (sum_{unordered} 1/lcm -
# 1/lcm(W)) / sum 1/w, all exact (Fractions).  Then prints the maxima the lemmas need:
#   VVs : max R over shapes with sigma < 29/8, < 19/4, < 31/6, and over all (must be 11/25, 16/29, 12/19, 20/31);
#   VV3 : max R2 over all shapes (must be 9/31).
# Non-connected antichains are handled in the proof by the component bound (2/5 + 2/S = 11/25 ordered; R/2 for R2).
# usage: vvsig_cert.py out_shapes.txt
import sys
from fractions import Fraction as F
from math import gcd
S = 50
def lcm(a, b): return a // gcd(a, b) * b
def norm(W):
    g = 0
    for w in W: g = gcd(g, w)
    return tuple(sorted(w // g for w in W))
def antichain(W): return len(set(W)) == len(W) and all(W[j] % W[i] for i in range(len(W)) for j in range(i + 1, len(W)))
RAT = [(a, b) for a in range(2, S) for b in range(2, S) if a != b and a + b < S and gcd(a, b) == 1]
sh2 = set()
for a, b in RAT:                      # extend (1): {a*1} U {b*1}
    W = norm((a, b))
    if antichain(W): sh2.add(W)
sh3 = set()
for W in sh2:
    for w in W:
        for a, b in RAT:
            V = norm(tuple(a * x for x in W) + (b * w,))
            if len(V) == 3 and antichain(V): sh3.add(V)
def stats(W):
    D = sum(F(1, w) for w in W); mx = max(W)
    pr = [(W[i], W[j]) for i in range(3) for j in range(i + 1, 3)]
    N = sum(F(1, lcm(v, w)) for v, w in pr)
    l3 = lcm(lcm(W[0], W[1]), W[2])
    return mx * D, 2 * N / D, (N - F(1, l3)) / D
rows = sorted((stats(W) + (W,)) for W in sh3)
with open(sys.argv[1], 'w') as f:
    f.write('# connected S-tight primitive 3-shapes, S = %d: %d shapes.  columns: w1 w2 w3 sigma R R2\n' % (S, len(rows)))
    for s, R, R2, W in rows: f.write('%d %d %d %s %s %s\n' % (W + (s, R, R2)))
print('S = %d: %d pair shapes, %d connected 3-shapes' % (S, len(sh2), len(rows)))
for lim in (F(29, 8), F(19, 4), F(31, 6), None):
    sub = [(R, W, s) for s, R, R2, W in rows if lim is None or s < lim]
    R, W, s = max(sub)
    print('VVs: max R over shapes with sigma < %s: %s = %.6f at %s (sigma %s); attained by %d shape(s)'
          % (lim if lim else 'inf', R, float(R), W, s, sum(1 for x in sub if x[0] == R)))
R2, W = max((R2, W) for s, R, R2, W in rows)
print('VV3: max R2 over all shapes: %s = %.6f at %s; attained by %d shape(s)' % (R2, float(R2), W, sum(1 for x in rows if x[2] == R2)))
print('component bounds (non-connected): ordered R <= max(4/S, 2/5 + 2/S) = %s;  R2 <= R/2 <= %s' % (max(F(4, S), F(2, 5) + F(2, S)), (F(2, 5) + F(2, S)) / 2))
