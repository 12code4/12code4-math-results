import sys, numpy as np, time
from math import gcd
import probe3
from probe import cdiv
for n, M in [(200, 32000), (400, 144000), (1000, 800000)]:
    S = probe3.setup(n, M); sv = np.array(S['sv']); bv = S['bv']; d1 = S['d1']
    L = M // sv; D1 = np.array([d1[int(v)] for v in sv])
    g = np.gcd.outer(sv, sv); l = np.outer(sv, sv) // g; U0 = L[:, None] + L[None, :] - (-(-M // l))
    iu = np.triu_indices(len(sv), 1)
    need_pairs = int((U0[iu] < n + 3).sum()); need_single = int((L < n + 1).sum())
    slackmin = int((U0 - np.minimum(D1[:, None] + D1[None, :], n + 3))[iu].min())
    # extra loss E(v) = sum_i (ceil(M/lcm(b_i, v)) - 1)
    E = np.zeros(len(sv), dtype=np.int64)
    for b in bv:
        gg = np.gcd(sv, b); ll = sv // gg * b; E += (-(-M // ll)) - 1
    print(n, M, 'pairs', len(iu[0]), 'pairs with U0 < n+3:', need_pairs, 'singles with L < n+1:', need_single, 'of', len(sv),
          '| min slack', slackmin, '| big classes', len(bv), '| E(v) max', int(E.max()), 'mean %.1f' % E.mean())
