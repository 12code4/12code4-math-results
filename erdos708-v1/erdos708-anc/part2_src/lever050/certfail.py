# lever050 (Claude, 2026-12-05): certified failure of D4P-VVu-S (split lever) at given (n, M0), checkers A and B.
# A: dqps_A.certify_fail_split (some non-empty piece fails unsplit at every grid point (T 1.50..4.50 step 1/100,
#    lam i/8) and, for every r = i/200 < rho_j, Part A or Part B fails at every grid point).
# B: dqps_B.Row.fails_split on the piece A found (B certifies it on its own), else B's full scan.
# usage: certfail.py kex n M
import sys, time
sys.dont_write_bytecode = True
sys.path.insert(0, '/path/to/erdos-708/src/hall_dec3/lever050')
from fractions import Fraction as F
import levsetup as L
kex, n, M = (int(x) for x in sys.argv[1:4]); c = F(M, n * n); t0 = time.time()
ok, used = L.SA[kex].check_n_split(c, n, detail=True); cand = [j for j, g in used if g is None]
print('checker A search: failing pieces %s' % cand, flush=True)
ja = []
for j in cand:
    ja = L.SA[kex].certify_fail_split(c, n, js=[j])
    if ja: break
print('D4P-VVu-S(k<=n+%d) checker A  n=%d M0=%d (c=%.5f): certified failing piece %s; %.0f s'
      % (kex, n, M, float(c), ja or 'NONE', time.time() - t0), flush=True)
t0 = time.time(); row = L.SB[kex].Row(c, n); jb = row.fails_split(js=ja) if ja else None
if jb is None: jb = row.fails_split()
print('D4P-VVu-S(k<=n+%d) checker B  n=%d M0=%d: certified failing piece %s; %.0f s'
      % (kex, n, M, jb if jb is not None else 'NONE', time.time() - t0), flush=True)
