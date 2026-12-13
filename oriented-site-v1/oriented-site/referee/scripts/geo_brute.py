"""Referee's own brute-force check of T h(s) = E_s[Delta + h(s')] for the site right-edge chain.

Independent of check2/ and src/: the occupied set C_t is built explicitly as a set of integer
positions (right edge r = 0), the occupancy of each candidate site y = 1 - 2j at time t+1 is
decided geometrically from its two neighbours y-1, y+1 in C_t (open w.p. p), and the sum over J
is truncated at JMAX (remainder < (1-p)^(JMAX-k), negligible). No closed-form tail is used.
State encoding under test: bit (i-1) of s  <->  b_i = [ -2i in C_t ], i = 1..k-1.
"""
import sys, random, itertools
import numpy as np

sys.path.insert(0, '/home/user/math-lab/problems/oriented-percolation/check2')

JMAX = 400


def occ_set(s, k, depth):
    C = {0}
    for i in range(1, k):
        if (s >> (i - 1)) & 1:
            C.add(-2 * i)
    for i in range(k, depth):
        C.add(-2 * i)
    return C


def Th_geo(h, k, p, s):
    C = occ_set(s, k, JMAX + 2 * k + 4)
    # q[j] = P(site y_j = 1-2j is occupied at t+1)
    q = []
    for j in range(JMAX + k + 2):
        y = 1 - 2 * j
        q.append(p if ((y - 1) in C or (y + 1) in C) else 0.0)
    n = k - 1
    tot = 0.0
    surv = 1.0  # P(c_0..c_{j-1} all 0)
    for j in range(JMAX):
        pj = surv * q[j]
        if pj > 0:
            # law of s' : coordinate i (bit i-1) occupied w.p. q[j+i]
            w = np.ones(1)
            for i in range(n, 0, -1):          # kron: first factor = highest bit
                w = np.kron(w, np.array([1 - q[j + i], q[j + i]]))
            tot += pj * (1 - 2 * j + float(w @ h))
        surv *= (1 - q[j])
    return tot


if __name__ == '__main__':
    from exactref import exact_fast
    from fastcheck import bound
    from fractions import Fraction as F
    random.seed(13122026)
    worst = 0.0; n = 0; nb = 0
    for k in range(2, 9):
        for trial in range(4):
            a = random.randint(1 << 14, (1 << 16) - 1)
            p = a / 65536
            H = np.array([random.randint(-(1 << 22), 1 << 22) for _ in range(1 << (k - 1))], dtype=np.int32)
            h = H.astype(float) / 2 ** 20
            ef = exact_fast([F(int(x), 1 << 20) for x in H], k, F(a, 65536))
            up = bound(H, k, a, 16, 20, 18, up=True)
            lo = bound(H, k, a, 16, 20, 18, up=False)
            for s in range(1 << (k - 1)):
                g = Th_geo(h, k, p, s)
                err = abs(g - float(ef[s]))
                worst = max(worst, err / max(1.0, abs(g)))
                n += 1
                D = g - h[s]
                # fast bracket (scale 2^-38) must contain our value up to float error
                if not (lo[s] / 2 ** 38 - 1e-9 <= D <= up[s] / 2 ** 38 + 1e-9):
                    print('BRACKET FAIL', k, a, s, D, lo[s] / 2 ** 38, up[s] / 2 ** 38)
                else:
                    nb += 1
    print(f'geometric brute vs check2 exact_fast: {n} (k,p,h,s) cases, k=2..8, max rel err {worst:.2e}')
    print(f'check2 directed-rounding bracket contains brute value: {nb}/{n}')
