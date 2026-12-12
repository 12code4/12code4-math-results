# half, VVu builder 2026-12-05: row X6C (S40, lower060/x6c.py, imported read-only and unchanged) at a given c:
# checker B on EVERY n of [lo, hi] (not a sample): B is run at checker A's least grid T for that n; if B cannot certify
# there, B is tried at every grid T (B's own search).  Prints the n that B could not certify (must be none).
# usage: x6c_everyB.py c lo hi
import sys, time
sys.dont_write_bytecode = True
from fractions import Fraction as F
sys.path.insert(0, '/path/to/erdos-708/src/hall_dec3/lower060')
import x6c
c, lo, hi = F(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]); t0 = time.time(); bad = []; own = 0
for n in range(lo, hi + 1):
    M0 = c * n * n; T = x6c.leastT(n, M0)
    if T is not None and x6c.checkB(n, M0, T): continue
    if any(x6c.checkB(n, M0, T2) for T2 in x6c.TG): own += 1; continue
    bad.append(n)
print('X6C checker B  c=%s: every n in [%d, %d] (%d values; at checker A\'s least T, B\'s own T-search for %d n): '
      'not certified %s; %.0f s' % (c, lo, hi, hi - lo + 1, own, bad or 'none', time.time() - t0), flush=True)
