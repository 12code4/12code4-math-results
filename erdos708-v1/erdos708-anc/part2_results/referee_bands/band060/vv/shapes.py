# Referee's own generator of the S-tight connected primitive antichain triples (S = 50) and the VVsigma / VV3 maxima.
# Written from lower060 note §2 and the VV* note's definitions only:
#   tight pair (v, w): (v + w)/gcd(v, w) < S ; connected = tight graph on the 3 vertices connected (>= 2 tight edges).
# For each shape: D = sum 1/v, N = sum_{unordered pairs} 1/lcm, R = 2N/D, sigma = v3*D, Q = (N - 1/lcm3)/D.
import sys
from fractions import Fraction as F
from math import gcd
S = int(sys.argv[1]) if len(sys.argv) > 1 else 50

def lcm(a, b): return a // gcd(a, b) * b

# tight ratios w/v = b/a (lowest terms), antichain pair => a >= 2, b >= 2, a != b, a + b < S
ratios = [(a, b) for a in range(2, S) for b in range(2, S) if a != b and a + b < S and gcd(a, b) == 1]
shapes = set()
for (a1, b1) in ratios:
    for (a2, b2) in ratios:
        x = lcm(a1, a2)
        y = x // a1 * b1
        z = x // a2 * b2
        if y == z: continue
        t = sorted((x, y, z))
        g = gcd(gcd(t[0], t[1]), t[2])
        t = tuple(v // g for v in t)
        # antichain check for all pairs
        if t[1] % t[0] == 0 or t[2] % t[0] == 0 or t[2] % t[1] == 0: continue
        shapes.add(t)

def tight(v, w): return (v + w) // gcd(v, w) < S or ((v + w) % gcd(v, w) == 0 and (v + w) // gcd(v, w) < S)
# sanity: every shape connected (>= 2 tight edges)
for t in shapes:
    e = sum(1 for (i, j) in ((0, 1), (0, 2), (1, 2)) if (t[i] + t[j]) // gcd(t[i], t[j]) < S)
    assert e >= 2, t
print('S =', S, 'tight ratios', len(ratios), 'connected primitive shapes', len(shapes))

steps = [F(29, 8), F(19, 4), F(31, 6)]
best = {s: (F(0), None) for s in steps + ['all']}
bestQ = (F(0), None)
for t in shapes:
    v1, v2, v3 = t
    D = F(1, v1) + F(1, v2) + F(1, v3)
    N = F(1, lcm(v1, v2)) + F(1, lcm(v1, v3)) + F(1, lcm(v2, v3))
    R = 2 * N / D
    sig = v3 * D
    for s in steps:
        if sig < s and R > best[s][0]: best[s] = (R, t, sig)
    if R > best['all'][0]: best['all'] = (R, t, sig)
    Q = (N - F(1, lcm(lcm(v1, v2), v3))) / D
    if Q > bestQ[0]: bestQ = (Q, t)
for s in steps + ['all']:
    print('max R over sigma <', s, ':', best[s][0], 'at', best[s][1:])
print('max (N - 1/lcm3)/D :', bestQ)
# component (not-connected) bound at S: max(4/S, 2/5 + 2/S)
print('not-connected bound max(4/S, 2/5+2/S) =', max(F(4, S), F(2, 5) + F(2, S)))
