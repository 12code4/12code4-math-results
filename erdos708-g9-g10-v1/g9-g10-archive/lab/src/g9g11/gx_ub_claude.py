"""Erdős #708, g(9)-g(11) relay (2026-12-13).  Window-free filter UB (Lemma U of the g(8) note,
src/g7f_core.UBCalc) on the TV residue of gx_tv_claude.c.  UB(A) >= h(A, I) for every window I of
length max A.  Table of g values used for proper subsets: proved g(k) for k <= 8, and the
hypothesis g(n-1) <= r (the relay hypothesis), g(n-2) <= r-2 or proved value.
Input lines: a_1 .. a_n (sorted, a_n = M).  Prints lines with UB > T as 'U a_1 .. a_n ub=..'.
usage: python3 gx_ub_claude.py n r gtable(e.g. 9:12,10:14) < in > out"""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import g7f_core
from g7f_core import UBCalc
n, r = int(sys.argv[1]), int(sys.argv[2]); T = r + 2
g = {0: 0, 1: 1, 2: 2, 3: 4, 4: 5, 5: 6, 6: 8, 7: 9, 8: 11}
for kv in (sys.argv[3].split(',') if len(sys.argv) > 3 and sys.argv[3] else []):
    k, v = map(int, kv.split(':')); g[k] = v
g[n - 1] = min(g.get(n - 1, r), r)
calc = {}; cnt = res = 0
for line in sys.stdin:
    A = tuple(map(int, line.split()))
    if not A: continue
    M = A[-1]
    if M not in calc: calc = {M: UBCalc(g)}
    ub = calc[M].ub(A); cnt += 1
    if ub > T: res += 1; print("U", *A, "ub=%d" % ub, flush=True)
print("# n=%d r=%d T=%d g=%s sets %d residue %d" % (n, r, T, g, cnt, res))
