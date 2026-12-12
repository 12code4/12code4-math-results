# d4low diagnostic: where S36's row D4L fails.  For c and n, uses S36's checker A (d4l.py -> band070/d3l_A.py,
# imported unchanged) at single n: T1 = least grid T with Case 1 (C1Q) certified, T2 = largest grid T with Case 2 (C2J)
# certified for some lambda in i/8; D4L passes at n iff some grid T has both (T1 <= T <= T2 at a common lambda).
# Also prints, at one n, the failing sub-condition of Case 2 per (T, lambda).  Diagnostic only.
# usage: diag_d4l.py c n1,n2,...  [detail_n]
import sys
sys.dont_write_bytecode = True
ARGS = sys.argv[1:]; sys.argv = [sys.argv[0], 'D4L']
sys.path.insert(0, '/path/to/erdos-708/src/hall_dec3/d4l')
import d4l
A = d4l.A
from fractions import Fraction as F
c = F(ARGS[0])
def T1(n):
    p = A.base(c, n, n); A.c_glob[0] = c
    return next((T for T in A.TG if A.case1(p, T)[0]), None)
def T2(n):
    p = A.base(c, n, n); A.c_glob[0] = c; best = None
    for T in A.TG:
        if any(A.case2(p, T, l)[0] for l in A.LAMS): best = T
    return best
for n in [int(x) for x in ARGS[1].split(',')]:
    a, b = T1(n), T2(n)
    print('c=%s n=%d: Case 1 needs T >= %s; Case 2 holds up to T = %s  -> %s' % (c, n, a, b, 'gap' if a > b else 'overlap'), flush=True)
if len(ARGS) > 2:
    n = int(ARGS[2]); p = A.base(c, n, n); A.c_glob[0] = c
    for T in [F(x, 100) for x in (190, 200, 210, 220, 230)]:
        ok1, w1 = A.case1(p, T)
        print('n=%d T=%s: Case 1 %s (worst %s); Case 2 holds for lam in' % (n, T, 'holds' if ok1 else 'fails', w1),
              [str(l) for l in A.LAMS if A.case2(p, T, l)[0]], flush=True)
