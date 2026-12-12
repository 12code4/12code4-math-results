# hall14: for each c: Aall (least A with (A+1)c > 8, plus 1), cheap-condition last failure on [2, nt], pair-option tail nt,
# allok at nt, nt+1, and at the D3 threshold n0 (from d3table.txt); a coarse m3 scan (step 500) for information only.
import sys, re
from fractions import Fraction as F
sys.dont_write_bytecode = True
import cnt11, m3gen, math
n0s = {}
for line in open('d3table.txt'):
    m = re.match(r'D3 c (\S+) n0 (\d+)', line)
    if m: n0s[F(m.group(1))] = int(m.group(2))
for cs in sys.argv[1:]:
    c = F(cs)
    A = 2
    while not ((A + 1) * c > 8): A += 1
    A += 1
    B, m1 = m3gen.setup(c, A); Dm = (m1 - 1) * m1 // 2
    a = 2 * c - 1; nt = max(1, math.ceil((2 * Dm + 1) / (2 * a)))
    while a * nt * nt - (2 * Dm + 1) * nt - (Dm - 1) * (Dm + 2) < 0: nt += 1
    lastc = None
    for n in range(2, nt + 1):
        d, M, _ = cnt11.cheap11(n, c, A)
        if not all(d.values()): lastc = n
    firstm3 = None; lastm3 = None
    for n in range(1000, nt + 1, 500):
        if m3gen.m3(n, c, A) is None:
            if firstm3 is None: firstm3 = n
        else: lastm3 = n; firstm3 = None
    chk = {x: cnt11.allok(x, c, A)[0] for x in (nt, nt + 1, n0s.get(c, nt))}
    print('c', c, 'Aall', A, 'm1', m1, 'Dmax', Dm, '| cheap last fail', lastc, '| pair tail nt', nt,
          '| coarse m3 scan (step 500): last fail', lastm3, '| allok at', chk, flush=True)
