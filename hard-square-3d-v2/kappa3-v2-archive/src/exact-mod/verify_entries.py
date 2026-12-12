"""Structurally different exact evaluation of single entries W_s = (M M^T V)_s.

Uses (M M^T)(s,s') = prod_i q(s_i | s_{i+1} | s'_i | s'_{i+1})  (O-line i touches E-lines i, i+1),
q(m) = number of independent sets of C_B disjoint from m, and sums over all s' with numpy
(exact: integer pieces kept below 2^63 before conversion to Python int).
usage: python3 -I verify_entries.py a B vec.f32 K cand_file
"""
import sys
import numpy as np

a, B, fn, K, cf = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3], int(sys.argv[4]), sys.argv[5]
S = [m for m in range(1 << B) if all(not ((m >> z) & 1 and (m >> ((z + 1) % B)) & 1) for z in range(B))]
L = len(S)
q = np.array([sum(1 for t in S if t & m == 0) for m in range(1 << B)], dtype=np.int64)
Sarr = np.array(S, dtype=np.int64)
v = np.memmap(fn, dtype='<f4', mode='r')
assert len(v) == L ** a


def digits(idx):
    return [(idx // L ** i) % L for i in range(a)]


def entry(sidx):
    s = digits(sidx)
    sm = [S[r] for r in s]
    blk = L ** (a - 1)
    total = 0
    # grid over s'_0..s'_{a-2}; array axes in C order: axis j <-> s'_{a-2-j}
    grids = np.meshgrid(*[np.arange(L)] * (a - 1), indexing='ij')
    sp = [None] * (a - 1)
    for j in range(a - 1):
        sp[a - 2 - j] = Sarr[grids[j]]
    for last in range(L):
        spm = sp + [np.full_like(sp[0], S[last])]
        C = np.ones_like(sp[0])
        for i in range(a):
            m = sm[i] | sm[(i + 1) % a] | spm[i] | spm[(i + 1) % a]
            C = C * q[m]
        Vf = np.asarray(v[last * blk:(last + 1) * blk], dtype=np.float64).reshape(C.shape)
        V = np.ldexp(Vf, K)
        assert np.all(V == np.floor(V)) and V.max() < 2.0 ** 53
        V = V.astype(np.int64)
        Cf = C.ravel()
        Vr = V.ravel()
        for sh in (0, 15, 30, 45):
            part = (Vr >> sh) & ((1 << 15) - 1)
            prod = Cf * part                      # < 2^28 * 2^15 = 2^43
            n = len(prod)
            for c0 in range(0, n, 1 << 19):       # chunk sums < 2^62
                total += int(prod[c0:c0 + (1 << 19)].sum()) << sh
    return total


for line in open(cf):
    i, W, Vs, r = line.split()
    i, W = int(i), int(W)
    got = entry(i)
    print(i, "W(ringcert) == W(product formula):", got == W)
