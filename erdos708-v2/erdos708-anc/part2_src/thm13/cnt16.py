# hall16: counting conditions of Theorem 13 (10/21 < c <= 1/2), exact Fractions.
#  cheap (real form M = c n^2, each a ratio increasing in n -> first passing n is a threshold):
#   S1, Ch, P2 (m <= 2, r = 0); mbig (Lemma I_A, Aall = 17: 18c/4 > 2 for c > 4/9);
#   l <= 1 (Prop L1'):  K5 : 21M >= 5(2n-1)(n+31);  HS_m'(D=1): M^3 >= 2n(2n-1)^4 (1+E_m')^2, m' = 2,3,4
#   l  = 2 (Prop L2) :  K5': 21M >= 5(2n-1)(n+33);  HS_m'(D=3): M^3 >= 2n(2n-1)^4 (3+E_m')^2, m' = 2,3,4
#   (E_2, E_3, E_4) = (1, 3, 7);  m' = 1 uses Ch (any D).
#  l >= 3 (3 <= l < m1): m3gen's options at k* = min(2n, n + l(l+1)/2); for n >= ntr the TRIPLE option alone holds for
#   every such l: k = n + Dm, Dm = m1(m1-1)/2: (3c-1)n^2 - 2Dm n - Dm^2 >= 0 and (21c-8)n^2 - 8(2Dm+5)n - 8Dm(Dm+5) >= 0
#   (both conditions decreasing in k, increasing in M; quadratics in n with positive leading coefficient: checked
#   past the larger root by evaluating at ntr and noting the vertex is below ntr).
# usage: cnt16.py c [c ...]
import sys, math
from fractions import Fraction as F
sys.dont_write_bytecode = True
sys.path.insert(0, '../thm10')
import m3gen
AALL = 17
E = {2: 1, 3: 3, 4: 7}
def real_cheap(n, c):
    M = c * n * n; A = AALL; d = {}
    d['S1'] = M * M >= 2 * n * (2 * n - 1) ** 2
    d['Ch'] = M ** 3 >= (2 * n) ** 3 * (2 * n - 1) ** 2
    d['P2'] = M * M >= 32 * n * (2 * n - 1) ** 2
    d['mbig'] = (A + 1) * M / (4 * n) - F(A * (A + 1), 2) >= 2 * n - 1
    d['K5'] = 21 * M >= 5 * (2 * n - 1) * (n + 31)
    d['K5p'] = 21 * M >= 5 * (2 * n - 1) * (n + 33)
    for mp in (2, 3, 4):
        d['HS%d_D1' % mp] = M ** 3 >= 2 * n * (2 * n - 1) ** 4 * (1 + E[mp]) ** 2
        d['HS%d_D3' % mp] = M ** 3 >= 2 * n * (2 * n - 1) ** 4 * (3 + E[mp]) ** 2
    return d
def triple_tail(c, Dm):
    a1, b1, c1 = 3 * c - 1, -2 * Dm, -Dm * Dm
    a2, b2, c2 = 21 * c - 8, -8 * (2 * Dm + 5), -8 * Dm * (Dm + 5)
    assert a1 > 0 and a2 > 0
    n = max(1, math.ceil(-b1 / (2 * a1)), math.ceil(-b2 / (2 * a2)))      # past both vertices
    while a1 * n * n + b1 * n + c1 < 0 or a2 * n * n + b2 * n + c2 < 0: n += 1
    return n
def l3_options(n, c):
    # m3gen.m3 restricted to l >= 3 (l = 2 is Prop L2), M = ceil(c n^2)
    M = -((-c.numerator * n * n) // c.denominator)
    B, m1 = m3gen.setup(c, AALL)
    for l in range(3, m1):
        m = l; k = min(2 * n, n + l * (l + 1) // 2)
        if 2 * M >= (k - 1) * (k + 2): continue
        if k * k <= 3 * M and 21 * M >= 8 * k * (k + 5): continue
        ok = False
        for A in range(2, 41):
            Bl = m3gen.bins(F(k * k, M), A); KK = min(A, -(-l // Bl)) if Bl > 0 else min(A, l)
            if any(F(M, k) * m3gen.cK(j, A) - F(j * (j + 1), 2) > k - 1 for j in range(2, KK + 1)): ok = True; break
        if not ok:
            for A in range(2, 41):
                Ba = m3gen.bins(F(4 * n * n, M), A); KK = min(A, -(-m // Ba))
                if any(F(M, 2 * n) * m3gen.cK(j, A) - F(j * (j + 1), 2) > k - 1 for j in range(2, KK + 1)): ok = True; break
        if not ok: return l
    return None
for cs in sys.argv[1:]:
    c = F(cs)
    B, m1 = m3gen.setup(c, AALL); Dm = (m1 - 1) * m1 // 2
    first = {}
    for n in range(2, 40000):
        for x, v in real_cheap(n, c).items():
            if v and x not in first: first[x] = n
            if not v and x in first: first[x] = None
        if len(first) == 14 and all(first.values()) and n > 2 * max(first.values()): break
    missing = [x for x in real_cheap(2, c) if x not in first]
    ntr = triple_tail(c, Dm)
    print('c %s Aall %d B %d m1 %d Dmax %d | cheap first hold at %s | not reached below 40000: %s | triple tail ntr %d'
          % (c, AALL, B, m1, Dm, first, missing, ntr), flush=True)
    chk = {x: l3_options(x, c) for x in (ntr, ntr + 1)}
    print('   l>=3 options (None = all hold) at ntr, ntr+1:', chk, flush=True)
