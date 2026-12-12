# Drives checker B at the points checker A reports: n0, n0+1, 2n0, N1 = 3000 (PASS with A's (T, lam)), n0-1 (FAIL on
# the whole grid), and the tail at N1 = 3000 with A's tail (T, lam).  Prints B's verdicts only.
import subprocess, sys
from fractions import Fraction as F
sys.dont_write_bytecode = True
from d2n5j_A import passes, tail, TG, LAMS
N0 = {'99/100': 178, '95/100': 207, '9/10': 248, '85/100': 303, '4/5': 370, '77/100': 417}
def B(*a): return subprocess.run(['python3', 'd2n5j_B.py'] + [str(x) for x in a], capture_output=True, text=True).stdout.strip()
for cs, n0 in N0.items():
    c = F(cs)
    for n in (n0, n0 + 1, 2 * n0, 3000):
        T, lam = passes(n, c); print(B('pass', cs, n, '%d/%d' % (T.numerator, T.denominator), '%d/%d' % (lam.numerator, lam.denominator)), flush=True)
    print(B('fail', cs, n0 - 1), flush=True)
    for T in TG:
        if T <= F(17, 12): continue
        if tail(c, 3000, T, 1)[0] is True and tail(c, 3000, T, 1)[1] is True: break
    print(B('tail', cs, 3000, '%d/%d' % (T.numerator, T.denominator), '1/1'), flush=True)
    print(B('mono', cs, n0), flush=True)
