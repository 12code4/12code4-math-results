# hall15: counting conditions of Theorem 12 at M = ceil(c n^2) (all conditions increasing in M), exact integers.
# Reuses hall13's m3gen.py (imported read-only) for S1/Ch/P2, Lemma I_A (m >= m1, 'mbig') and the l >= 2 options;
# replaces the l <= 1 branch (Triple'', needs 21c > 16) by Prop L1':
#   K4  : 71 M >= 20 (2n-1)(n+15)      (|V_min| >= 4: Lemma K4, union > (71/20) M/(2n-1) - 15 >= n)
#   HS2 : M^3 >= 8 n (2n-1)^4          (|V_min| = 2, Lemma HS, D <= 1, loss 1)
#   HS3 : M^3 >= 32 n (2n-1)^4         (|V_min| = 3, loss 3)
# (|V_min| = 1 uses Ch, already in m3gen.cheap.)  No ratio condition.
# usage: cnt15.py c [n0]   -> Aall, m1, pair-option tail nt, last failure of the cheap conditions on [2, nt],
#                             m3 (l >= 2 options) at nt, nt+1 and n0.
import sys, math, re
from fractions import Fraction as F
sys.dont_write_bytecode = True
sys.path.insert(0, '../thm10')
import m3gen
def cheap15(n, c, Aall):
    d, M, m1 = m3gen.cheap(n, c, Aall)
    del d['m3_l01']
    d['K4'] = 71 * M >= 20 * (2 * n - 1) * (n + 15)
    d['HS2'] = M ** 3 >= 8 * n * (2 * n - 1) ** 4
    d['HS3'] = M ** 3 >= 32 * n * (2 * n - 1) ** 4
    return d, M, m1
def allok(n, c, Aall):
    d, M, m1 = cheap15(n, c, Aall)
    if not all(d.values()): return False
    return m3gen.m3(n, c, Aall) is None
def Aall_of(c):
    A = 2
    while not ((A + 1) * c > 8): A += 1
    return A + 1
if __name__ == "__main__":
    n0s = {}
    for line in open('d3table.txt'):
        m = re.match(r'D3 c (\S+) n0 (\d+)', line)
        if m: n0s[F(m.group(1))] = int(m.group(2))
    for cs in sys.argv[1:]:
        c = F(cs); A = Aall_of(c)
        B, m1 = m3gen.setup(c, A); Dm = (m1 - 1) * m1 // 2
        a = 2 * c - 1; nt = max(1, math.ceil((2 * Dm + 1) / (2 * a)))
        while a * nt * nt - (2 * Dm + 1) * nt - (Dm - 1) * (Dm + 2) < 0: nt += 1
        lastc = None; lastk = {}
        for n in range(2, nt + 1):
            d, M, _ = cheap15(n, c, A)
            for x, v in d.items():
                if not v: lastk[x] = n
            if not all(d.values()): lastc = n
        n0 = n0s.get(c)
        chk = {x: allok(x, c, A) for x in (nt, nt + 1) + ((n0,) if n0 else ())}
        print('c', c, 'Aall', A, 'm1', m1, 'Dmax', Dm, '| cheap last fail', lastc, lastk, '| pair tail nt', nt,
              '| allok at', chk, flush=True)
