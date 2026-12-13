"""Referee's own float implementation of the paper's Lemma 4.1 (written from the paper, not from
check2/ or src/), run on ALL states of the k=18 certificate, compared with (i) check2's
directed-rounding brackets for every state and (ii) the geometric brute force (spot.py) on
random states."""
import sys, random, time
import numpy as np
sys.path.insert(0, '/home/user/math-lab/problems/oriented-percolation/check2')
from fastcheck import bound
from spot import Dstate

path = sys.argv[1]
d = np.load(path)
k = int(d['k']); a = int(d['a']); sc = int(d['scale_bits']); H = d['H']
p = a / 65536; n = k - 1; size = 1 << n
h = H.astype(np.float64) / 2 ** sc
t0 = time.time()
# G(M) by butterfly over subsets (index bit i-1 <-> coordinate i)
G = h.copy()
for i in range(n):
    G = G.reshape(-1, 2, 1 << i)
    G[:, 1, :] = (1 - p) * G[:, 0, :] + p * G[:, 1, :]
    G = G.reshape(size)
s = np.arange(size, dtype=np.int64)
# b_i for i = -1..2k : column i+1
bits = np.zeros((size, 2 * k + 3), dtype=np.int64)
bits[:, 1] = 1                                     # b_0
for i in range(1, k):
    bits[:, i + 1] = (s >> (i - 1)) & 1
bits[:, k + 1:] = 1                                # b_i = 1, i >= k
e = np.maximum(bits[:, :-1], bits[:, 1:])           # e[:, j] = max(b_{j-1}, b_j), j = 0..
pw = (1 << np.arange(n)).astype(np.int64)
R = np.full(size, G[size - 1] - 2 * (1 - p) / p)
for j in range(k - 1, -1, -1):
    Mj = (e[:, j + 1:j + k] * pw).sum(axis=1)       # bit i-1 <-> e_{j+i}
    R = np.where(e[:, j] == 1, p * G[Mj] + (1 - p) * (R - 2), R - 2)
D = 1 + R - h
print(f'k={k}: own float max D = {D.max():.10e} at {int(D.argmax())}  ({time.time()-t0:.1f}s)')
up = bound(H, k, a, 16, sc, 18, up=True) / 2 ** 38
lo = bound(H, k, a, 16, sc, 18, up=False) / 2 ** 38
bad = np.sum((D < lo - 1e-11) | (D > up + 1e-11))
print(f'states outside check2 bracket (tol 1e-11): {bad} of {size};  max|D - up| = {np.abs(D-up).max():.2e}')
print(f'check2 rigorous max upper bound = {up.max():.10e}')
random.seed(1)
cache = {}
errs = [abs(Dstate(h, k, p, st, cache) - D[st]) for st in random.sample(range(size), 40)]
print(f'own float vs geometric brute on 40 random states: max abs diff {max(errs):.2e}')
