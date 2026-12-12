# hall15: counting conditions for the range 1/2 < c <= 40/71 (Theorem 12(b)): l <= 1 branch by Prop L1'':
#   K5 : 21 M >= 5 (2n-1)(n+31)     (|V_min| >= 5: Lemma K5, union > (21/5) M/(2n-1) - 31 >= n)
#   HS2, HS3, HS4 : M^3 >= 2n(2n-1)^4 (2^(m'-1))^2, m' = 2, 3, 4   (Lemma HS)
# plus m3gen's S1/Ch/P2/mbig (Aall = 17 for every c >= 1/2: (Aall+1)c/4 > 2; bins from 4/c <= 8 cover (tau,2n))
# and the l >= 2 options (m3gen.m3) at nt(c), nt(c)+1 and the D4 threshold.
# Cheap conditions in REAL form (M = c n^2): each is a ratio increasing in n, so the first passing n is a threshold.
# usage: cnt15b.py c n0D4 [c n0D4 ...]
import sys, math
from fractions import Fraction as F
sys.dont_write_bytecode = True
sys.path.insert(0, '../thm10')
import m3gen
AALL = 17
def real_cheap(n, c):
    M = c * n * n; A = AALL; d = {}
    d['S1'] = M * M >= 2 * n * (2 * n - 1) ** 2
    d['Ch'] = M ** 3 >= (2 * n) ** 3 * (2 * n - 1) ** 2
    d['P2'] = M * M >= 32 * n * (2 * n - 1) ** 2
    d['mbig'] = (A + 1) * M / (4 * n) - F(A * (A + 1), 2) >= 2 * n - 1
    d['K5'] = 21 * M >= 5 * (2 * n - 1) * (n + 31)
    for mp in (2, 3, 4): d['HS%d' % mp] = M ** 3 >= 2 * n * (2 * n - 1) ** 4 * 4 ** (mp - 1)
    return d
args = sys.argv[1:]
for i in range(0, len(args), 2):
    c = F(args[i]); n0 = int(args[i + 1])
    B, m1 = m3gen.setup(c, AALL); Dm = (m1 - 1) * m1 // 2
    first = {}
    for n in range(2, 20000):
        for x, v in real_cheap(n, c).items():
            if v and x not in first: first[x] = n
            if not v and x in first: first[x] = None    # would contradict monotonicity
        if len(first) == 8 and all(first.values()) and n > 2 * max(first.values()): break
    out = 'c %s Aall %d B %d m1 %d Dmax %d | real-form cheap conditions first hold at %s' % (c, AALL, B, m1, Dm, first)
    if 2 * c > 1:
        a = 2 * c - 1; nt = max(1, math.ceil((2 * Dm + 1) / (2 * a)))
        while a * nt * nt - (2 * Dm + 1) * nt - (Dm - 1) * (Dm + 2) < 0: nt += 1
        chk = {x: m3gen.m3(x, c, AALL) is None for x in (nt, nt + 1, n0)}
        out += ' | pair tail nt %d | l>=2 options hold at %s' % (nt, chk)
    print(out, flush=True)
