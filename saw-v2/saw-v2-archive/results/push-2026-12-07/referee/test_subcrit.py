#!/usr/bin/env python3
"""Validate loopw.py (Lemma A + Schur + loop assembly) against brute-force NRW loop DP at subcritical z.
Usage: test_subcrit.py d z Nnrw Nsrw ntests seed"""
import sys, numpy as np, itertools
sys.path.insert(0, '/tmp/referee_h')
from loopw import LoopW
d, z, Nn, Ns, ntests, seed = int(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
rng = np.random.default_rng(seed)
Ntab = 12
# SRW generating function C0(x; z') truncated at Ns steps on a periodic box (no wrap effects for |x|_1<=Ntab)
zp = z / (1 + (2 * d - 1) * z * z)
R = (Ns + Ntab) // 2 + 1
L = 2 * R + 1
P = np.zeros((L,) * d); P[(0,) * d] = 1.0
acc = P.copy()
for n in range(Ns):
    Q = np.zeros_like(P)
    for i in range(d):
        Q += np.roll(P, 1, axis=i) + np.roll(P, -1, axis=i)
    P = zp * Q
    acc += P
C = {}
def rec(prefix, maxv, rem):
    if len(prefix) == d:
        C[tuple(prefix)] = acc[tuple(prefix)]; return
    for v in range(min(maxv, rem), -1, -1):
        rec(prefix + [v], v, rem - v)
rec([], Ntab, Ntab)
lw = LoopW(d, z, C, Ntab)

# brute-force NRW loops avoiding A
Rn = Nn // 2 + 1
Ln = 2 * Rn + 1
dirs = []
for i in range(d):
    for s in (1, -1):
        v = [0] * d; v[i] = s; dirs.append(tuple(v))
def brute(A):
    mask = np.ones((Ln,) * d)
    for y in A: mask[tuple(np.array(y) % Ln)] = 0
    P = np.zeros((2 * d,) + (Ln,) * d)
    for c, v in enumerate(dirs):
        P[c][tuple(np.array(v) % Ln)] = z
    P *= mask
    ret = np.zeros(2 * d)   # sum of weights arriving at 0 with arrival a
    o = (0,) * d
    ret += P[(slice(None),) + o]
    for n in range(Nn - 1):
        Q = np.zeros_like(P)
        tot = P.sum(axis=0)
        for b, v in enumerate(dirs):
            src = tot - P[b ^ 1]           # previous arrival a != -b
            Q[b] = np.roll(src, shift=v, axis=tuple(range(d)))
        P = z * Q * mask
        ret += P[(slice(None),) + o]
    return np.array([1 + ret.sum() - ret[b ^ 1] for b in range(2 * d)])

def random_window(k):
    # random SAW of k steps ending at 0; return past sites
    while True:
        pos = [(0,) * d]; ok = True
        for _ in range(k):
            v = dirs[rng.integers(2 * d)]
            nxt = tuple(a + b for a, b in zip(pos[-1], v))
            if nxt in pos: ok = False; break
            pos.append(nxt)
        if ok:
            end = pos[-1]
            return [tuple(a - b for a, b in zip(p, end)) for p in pos[:-1]]
worst = 0
for t in range(ntests):
    k = [0, 1, 2, 4, 6, 8][t % 6]
    A = random_window(k)
    wb = brute(A)
    wl = lw.weights_batch(np.array([A], dtype=np.int64).reshape(1, k, d))[0]
    Aset = set(A)
    for b, v in enumerate(dirs):
        if v in Aset: continue
        r = abs(wb[b] - wl[b]) / wb[b]
        worst = max(worst, r)
    print('test', t, 'k', k, 'max rel diff so far', '%.2e' % worst, 'w sample', wl[0], wb[0])
print('RESULT d=%d z=%g worst rel diff %.3e' % (d, z, worst))
