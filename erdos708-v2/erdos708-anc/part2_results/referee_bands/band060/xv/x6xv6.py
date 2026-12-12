# S23 X6 (own, exact intervals; formulas from S23 §2.3) and S23 XV6 (REF-2's xv6.py) at M0 = c n^2, for the hand-over
# above the X6C / XV7 ranges. X6 is monotone in n and M (S23 §2.4).
import sys
sys.dont_write_bytecode = True
sys.path.insert(0, '/path/to/erdos-708/results/hall_dec3/referee_s27_s29/xv7')
from fractions import Fraction as F
from xv7 import params, Psi, LGRID
from ivx import V, root, vmax, LT, LE, AND
import xv6
def X6(p, c, T):
    T = F(T); n = p.n; M = p.M; A0 = p.Ab; w = p.omp; ts = F(c) / 2
    a0 = n * w.sq() + A0.sq() / 2
    C1 = AND(LT(a0, 1), LT(a0 + (1 - A0 * ts / 2) / T, 1), LE(c, T * A0))   # last: REF-2's c <= T(1+eta)
    Yh = T * n * A0; th = Psi(Yh, p.tau) / (2 * M)
    lhs = vmax(root(Yh, 2), Yh / (2 * p.M16) + p.M16 / 2)
    C2 = AND(LT(th, 1), LE(lhs, (1 - th) * p.sqM))
    return AND(C1, C2)
TG = [F(j, 100) for j in range(110, 451)]
for c, n in ((F(3, 5), 409), (F(3, 5), 408), (F(13, 20), 340), (F(13, 20), 339)):
    p = params(n, c); r = [X6(p, c, T) for T in TG]
    print('S23 X6 c=%s n=%d: T/F/? over %d T: %d/%d/%d' % (c, n, len(TG), r.count(True), r.count(False), r.count(None)), flush=True)
for c, n in ((F(3, 5), 931), (F(3, 5), 930), (F(13, 20), 759), (F(13, 20), 758)):
    print('S23 XV6 (REF-2 xv6.py) c=%s n=%d: T/F/? %s' % (c, n, xv6.scan(n, c)), flush=True)
