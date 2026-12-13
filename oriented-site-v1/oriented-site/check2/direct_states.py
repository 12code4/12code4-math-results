"""Third evaluation, for a few states of a real certificate: no transform, no recursion.
D(s) = sum_{j>=0} P(J=j) [1 - 2j + E(h(s') | J=j)] - h(s), with E(h(s')|J=j) summed directly over all
subsets of the free window positions (exact integers), and the j >= k tail summed in closed form."""
import sys, random
from fractions import Fraction as F
import numpy as np

path = sys.argv[1]
d = np.load(path); H = d['H']; k = int(d['k']); a = int(d['a']); m = int(d['m']); sc = int(d['scale_bits'])
p = F(a, 1 << m); n = k - 1
states = [int(x) for x in sys.argv[2:]]
random.seed(7)
states += [random.randrange(1 << n) for _ in range(3)]


def Eh_given_mask(free):
    # exact E h(t), t has bits only in 'free' positions, each Bernoulli(p)
    pos = [i for i in range(n) if free >> i & 1]
    num = 0
    N = 1 << m
    for sub in range(1 << len(pos)):
        t = 0; c = 0
        for idx, i in enumerate(pos):
            if sub >> idx & 1:
                t |= 1 << i; c += 1
        num += a ** c * (N - a) ** (len(pos) - c) * int(H[t])
    return F(num, N ** len(pos) * (1 << sc))


mu = Eh_given_mask((1 << n) - 1)
for s in states:
    b = [1] + [(s >> (i - 1)) & 1 for i in range(1, k)]
    bb = lambda i: 0 if i < 0 else (b[i] if i < k else 1)
    q = lambda j: p if (bb(j - 1) | bb(j)) else F(0)
    tot = F(0); surv = F(1)
    for j in range(k):
        PJ = surv * q(j)
        if PJ:
            free = 0
            for i in range(1, k):
                if q(j + i):
                    free |= 1 << (i - 1)
            tot += PJ * (1 - 2 * j + (Eh_given_mask(free) if j < k - 1 else mu))
        surv *= 1 - q(j)
    # J >= k: P(J = k + t) = surv (1-p)^t p ; E[1 - 2J] = 1 - 2(k + (1-p)/p) ; s' ~ mu_p
    tot += surv * (1 - 2 * (k + (1 - p) / p) + mu)
    D = tot - F(int(H[s]), 1 << sc)
    print(f'state {s}: D = {float(D):.15e}', flush=True)
