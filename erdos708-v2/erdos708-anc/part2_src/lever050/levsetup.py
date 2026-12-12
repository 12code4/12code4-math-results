# lever050 (Claude, 2026-12-05): loads separate module copies of lever050/dqps_A.py and dqps_B.py for KEX = 1 (S38's
# D4P-VVu, k <= n+1) and KEX = 3 (half note's D4P-VVu, k <= n+3) and sets the tables exactly as band050/worklist050
# does through half/d4puf.setup / half/dqpuf.setup (pieces 1/200, rho4 and u4 tables to s = 7.5).
import sys, importlib.util
sys.dont_write_bytecode = True
from fractions import Fraction as F
ROOT = '/path/to/erdos-708'; HD = ROOT + '/src/hall_dec3'; RES = ROOT + '/results/hall_dec3'
RHO_T = RES + '/half/eve/vvs_q4_d200_s75.txt'; U_T = RES + '/half/vvu/vvu_q4_d200_s75.txt'
def _load(path, name):
    spec = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m); return m
def _tab(path):
    t = {}
    for line in open(path):
        if not line.startswith('#'):
            a, b = line.split()[:2]; t[F(a)] = F(b)
    return t
RHO, UT = _tab(RHO_T), _tab(U_T); H = F(1, 200); SMAX = max(RHO)
assert all(F(4) + j * H in RHO for j in range(1, int((SMAX - 4) * 200) + 1))
assert all(F(4) + j * H in UT for j in range(1, int((max(UT) - 4) * 200) + 1))
SA, SB = {}, {}
for kex in (1, 3):
    a = _load(HD + '/lever050/dqps_A.py', 'dqpsA%d' % kex); a.setq(4); a.KEX = kex; a.H = H
    a.RHO.clear(); a.RHO.update(RHO); a.UT.clear(); a.UT.update(UT)
    b = _load(HD + '/lever050/dqps_B.py', 'dqpsB%d' % kex); b.KEX = kex; b.H = H
    b.RH.clear(); b.RH.update(RHO); b.SMAX = SMAX; b.UB.clear(); b.UB.update(UT)
    assert a.Q == 4 and b.Q == 4
    SA[kex], SB[kex] = a, b
