# D3k3 (row D3 with k_max = n+3, as in below23/h17k3.py) re-checked with the independent interval checker ref17.py.
from fractions import Fraction as F
import sys; sys.argv = ['ref17']
import ref17 as R
R.P['D3k3'] = (3, 3, F(4, 15), 8, 7, F(2))
c = F(1, 2); n0 = 1391829; Ts = F(76, 25); ls = F(0)
G = [F(i, 100) for i in range(150, 501)]; L = [F(i, 4) for i in range(5)]
p = R.cpass(n0, c, 'D3k3', Ts, ls)
f = all(R.cfail(n0 - 1, c, 'D3k3', T, lam) for T in G for lam in L)
print('D3k3 c=1/2: certified pass at (n0=%d, T=%s, lam=%s): %s | certified failure at n0-1 for all %d (T in [3/2,5], lam): %s'
      % (n0, Ts, ls, p, len(G) * len(L), f), flush=True)
