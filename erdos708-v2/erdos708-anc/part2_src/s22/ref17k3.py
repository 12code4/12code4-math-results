# wrapper: ref17.py (imported read-only, unchanged) with an added D3k3 entry = D3 with k_max = n + 3.
import sys
sys.dont_write_bytecode = True
import os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'thm14'))
from fractions import Fraction as F
import ref17
ref17.P['D3k3'] = (3,) + ref17.P['D3'][1:]
name, c, n0, Ts, ls, Tlo, Thi = sys.argv[1], F(sys.argv[2]), int(sys.argv[3]), F(sys.argv[4]), F(sys.argv[5]), F(sys.argv[6]), F(sys.argv[7])
G = [F(i, 100) for i in range(int(Tlo * 100), int(Thi * 100) + 1)]; L = [F(i, 4) for i in range(5)]
p = ref17.cpass(n0, c, name, Ts, ls)
f = all(ref17.cfail(n0 - 1, c, name, T, lam) for T in G for lam in L)
print('%s c=%s: certified pass at (n0=%d, T=%s, lam=%s): %s | certified failure at n0-1 for all %d (T, lam): %s'
      % (name, c, n0, Ts, ls, p, len(G) * len(L), f), flush=True)
