# Referee's own counting-row checker (S27 note §2-§5): S1, Ch, P2 (gsdemand note), TRI (K3 + window loss 7), LOC (loc.c).
# usage: cntrow.py c_num c_den n_lo n_hi [Mmode]   Mmode: 'M0' (ceil(c n^2)) ; or file of "n M" lines via --pts FILE
import sys, pickle, subprocess
from fractions import Fraction as F
vals = pickle.load(open('k3_shapes.pkl', 'rb'))
CAP = F(397, 144)
low = sorted([(v, k) for k, v in vals.items() if v < CAP])   # shapes that can lower kappa below 397/144
def kappa(r1, r2):
    for v, (a, b, c) in low:
        if F(c, b) <= r2 and F(c, a) <= r1: return v
    return CAP
def conds(n, M):
    S1 = M * M >= 2 * n * (2 * n - 1) ** 2
    Ch = M ** 3 >= (2 * n) ** 3 * (2 * n - 1) ** 2
    P2 = M * M >= 32 * n * (2 * n - 1) ** 2
    r1 = F((2 * n - 1) * (n + 1), M); r2 = F((2 * n - 1) * (n + 3), 2 * M)
    TRI = kappa(r1, r2) * M >= (n + 7) * (2 * n - 1)
    return S1, Ch, P2, TRI
if __name__ == '__main__':
    if sys.argv[1] == '--pts':
        pts = [tuple(map(int, l.split()[:2])) for l in open(sys.argv[2])]
    else:
        c = F(int(sys.argv[1]), int(sys.argv[2])); lo, hi = int(sys.argv[3]), int(sys.argv[4])
        pts = [(n, -((-c.numerator * n * n) // c.denominator)) for n in range(lo, hi + 1)]
    inp = ''.join('%d %d\n' % p for p in pts)
    out = subprocess.run(['./loc'], input=inp, capture_output=True, text=True).stdout.split('\n')
    for (n, M), lo_ in zip(pts, out):
        f = lo_.split(); assert int(f[0]) == n and int(f[1]) == M
        S1, Ch, P2, TRI = conds(n, M); LOC = f[2] == '1'
        allok = S1 and Ch and P2 and TRI and LOC
        print(n, M, int(S1), int(Ch), int(P2), int(TRI), int(LOC), int(allok), 'locslack=%s k=%s dp=%s' % (f[3], f[4], f[7]))
