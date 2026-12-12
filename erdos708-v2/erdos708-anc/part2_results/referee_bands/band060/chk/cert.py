# Driver: certified pass of a row at (n, M0) on the grid T = j/100, lam = i/8 (float search proposes points).
import sys, time
from fractions import Fraction as F
import rows, fl

def exact_pass(row, n, M0, j, i):
    c = rows.Ctx(row, n, M0); T = F(j, 100)
    if row == 'X6C':
        return rows.x6c(c, T) is True
    if not rows.hall(c.R['hall'], n, M0): return False
    c1 = rows.case1_D3Y(c, T) if row == 'D3Y' else rows.case1_DqL(c, T)
    if c1 is not True: return False
    return rows.case2_row(c, T, F(i, 8)) is True

def certify(row, n, M0, maxpts=8, quick=False):
    M0 = F(M0)
    if row != 'X6C' and not rows.hall(rows.RS[row]['hall'], n, M0): return None
    for (j, i) in fl.search_row(row, n, float(M0), maxpts, quick):
        if exact_pass(row, n, M0, j, i): return (F(j, 100), None if i is None else F(i, 8))
    return None

if __name__ == '__main__':
    row = sys.argv[1]; c = F(sys.argv[2]); n1, n2 = int(sys.argv[3]), int(sys.argv[4])
    step = int(sys.argv[5]) if len(sys.argv) > 5 else 1
    for n in range(n1, n2 + 1, step):
        t0 = time.time(); r = certify(row, n, c * n * n)
        print(row, c, n, 'PASS' if r else 'NOPASS', r, '%.1fs' % (time.time() - t0), flush=True)
