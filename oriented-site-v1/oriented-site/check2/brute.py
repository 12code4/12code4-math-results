"""Brute-force reference for E_s[dr + h(s')] by enumerating open bits (exact Fractions).

Enumerate open bits o_0..o_{L-1}, L = 2k.  c_j = o_j & (b_{j-1} | b_j), b_{-1} = 0, b_j = 1 (j >= k).
If J < m0 := L-k+1 the new window c_J..c_{J+k-1} lies inside the enumerated bits: exact.
The remaining mass (J >= m0, i.e. c_0..c_{m0-1} all 0) is handled exactly: given that event,
J - m0 ~ Geometric(p) on {0,1,...} (q_j = p for j >= m0 >= k) and the window bits
c_{J+1..J+k-1} are iid Bernoulli(p) independent of J, so its contribution is
   P(J >= m0) * (1 - 2(m0 + (1-p)/p) + E_{mu_p} h).
"""
from fractions import Fraction as F
from itertools import product


def bits_of_state(s, k):
    return [1] + [(s >> (i - 1)) & 1 for i in range(1, k)]


def brute(h, k, p, s):
    b = bits_of_state(s, k)
    bb = lambda i: 0 if i < 0 else (b[i] if i < k else 1)
    L = 2 * k
    m0 = L - k + 1
    tot = F(0)
    tail_mass = F(0)
    for o in product((0, 1), repeat=L):
        w = F(1)
        for x in o:
            w *= p if x else (1 - p)
        c = [o[j] & (bb(j - 1) | bb(j)) for j in range(L)]
        J = next((j for j in range(L) if c[j]), None)
        if J is None or J >= m0:
            # all of c_0..c_{m0-1} are 0
            tail_mass += w
            continue
        sp = sum(c[J + i] << (i - 1) for i in range(1, k))
        tot += w * (1 - 2 * J + h[sp])
    mu = F(0)
    for t in range(1 << (k - 1)):
        n1 = bin(t).count('1')
        mu += p ** n1 * (1 - p) ** (k - 1 - n1) * h[t]
    tot += tail_mass * (1 - 2 * (m0 + (1 - p) / p) + mu)
    return tot
