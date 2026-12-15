"""CRT reconstruction and exact Collatz-Wielandt check for the n=19 certificate (referee's code)."""
import numpy as np
from fractions import Fraction
n = 19
v = np.fromfile('V19.u64', dtype='<u8')
w64 = np.load('w64.npy'); wp = np.load('wp.npy')
P = (1 << 61) - 1; M = 1 << 64
inv = pow(M % P, -1, P)
CLAIM = Fraction(6907216109423827846143381671, 3152754558121374)
BOUND = 2 ** 57 * int(v.max())          # w(b) <= (#orientations of 57 edges) * max v
assert BOUND < M * P
best = None; secbest = {}
viol = 0; eq = []
N, D = CLAIM.numerator, CLAIM.denominator
for b in range(1 << n):
    x = int(w64[b]); y = int(wp[b])
    t = ((y - x) * inv) % P
    w = x + M * t          # unique in [0, M*P)
    vb = int(v[b])
    assert 0 < w <= BOUND
    if w * D > N * vb:
        viol += 1
    if w * D == N * vb:
        eq.append(b)
    p = bin(b).count('1')
    r = Fraction(w, vb)
    if p not in secbest or r > secbest[p][0]:
        secbest[p] = (r, b)
mx = max(secbest.values())
print('violations of w(b)*D <= N*v(b):', viol)
print('b attaining the claimed max:', eq[:10], len(eq))
print('exact overall max:', mx[0], 'at b =', mx[1], ' equals claim:', mx[0] == CLAIM)
for p in sorted(secbest):
    print('  sector %2d max %.6f at b=%d' % (p, float(secbest[p][0]), secbest[p][1]))
# n-th root: check 4.4617572824^19 >= max and 4.4617572823^19 < max
up = Fraction(44617572824, 10 ** 10); dn = Fraction(44617572823, 10 ** 10)
print('4.4617572824^19 >= max:', up ** 19 >= mx[0], '; 4.4617572823^19 < max:', dn ** 19 < mx[0])
print('T(0,0) = w(0)/v(0) =', Fraction(int(w64[0]) + 0, 1) if False else None)
# lower Collatz-Wielandt bound in sector 9 (Mv >= lam v with v > 0 implies rho >= lam), and sector-0 entry
mn = None
for b in range(1 << n):
    if bin(b).count('1') == 9:
        x = int(w64[b]); y = int(wp[b]); w = x + M * (((y - x) * inv) % P)
        r = Fraction(w, int(v[b]))
        mn = r if mn is None or r < mn else mn
print('sector 9 min ratio (lower bound on rho): %.6f ; rho^(1/19) >= %.10f' % (float(mn), float(mn) ** (1 / 19)))
print('w(0)/v(0) = T(0,0) =', Fraction(int(w64[0]) + M * (((int(wp[0]) - int(w64[0])) * inv) % P), int(v[0])))
