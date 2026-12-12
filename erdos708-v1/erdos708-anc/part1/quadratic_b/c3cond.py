"""Class-3 per-modulus sufficient condition (exact rationals).

For n, M (M >= n^2) and delta in {0,1}, enumerate every admissible class-3
modulus d = p*u (p = least prime of d, p <= u, d > Y = M/n, q = floor(M/d) >= u,
u <= n-1) and test the sufficient condition of Lemma C3 in the note:

  theta_d * (n + u - 1 - q) <= u - 1 - delta,
  theta_d = rho + (1 + (1+delta)*rho) / (sigma - delta),   rho = gamma_d / d,

where sigma = ceil(sqrt(floor(Y)+1)) and gamma_d is one of
  'crude'  : gamma = u                                     (gcd <= u_d)
  'exact'  : largest proper divisor g of d with 2g^2 <= M (3g^2 <= M if g = d/2)
  'simple' : min(u, floor(sqrt(M/2))), and if p = 2 and 3u^2 > M: min(d//3, ...)
Prints the least slack  (u-1-delta) - theta*(n+u-1-q)  over d.
"""
import sys
from fractions import Fraction as F
from math import isqrt

def spf_table(N):
    s = list(range(N + 1))
    i = 2
    while i * i <= N:
        if s[i] == i:
            for j in range(i * i, N + 1, i):
                if s[j] == j:
                    s[j] = i
        i += 1
    return s

def divisors(x, spf):
    fs = {}
    while x > 1:
        p = spf[x]; fs[p] = fs.get(p, 0) + 1; x //= p
    ds = [1]
    for p, e in fs.items():
        ds = [d * p ** k for d in ds for k in range(e + 1)]
    return ds

def gamma(d, u, p, M, mode, spf):
    if mode == 'crude':
        return u
    if mode == 'simple':
        g = min(u, isqrt(M // 2))
        if p == 2 and 3 * u * u > M:
            g = min(d // 3, isqrt(M // 2))
        return g
    best = 1
    for g in divisors(d, spf):
        if g >= d:
            continue
        if 2 * g == d:
            ok = 3 * g * g <= M
        else:
            ok = 2 * g * g <= M
        if ok and g > best:
            best = g
    return best

def worst(n, M, delta, mode, spf):
    Yf = M // n            # floor(Y)
    sigma = isqrt(Yf + 1)
    if sigma * sigma < Yf + 1:
        sigma += 1
    best = None
    for u in range(2, n):
        # d = p*u > Y, q = M//d >= u ; p <= u, p prime, spf(u) >= p
        pu = spf[u]
        for p in range(2, min(u, pu) + 1):
            if spf[p] != p:
                continue
            d = p * u
            if d * n <= M:     # need d > M/n
                continue
            q = M // d
            if q < u:
                continue
            g = gamma(d, u, p, M, mode, spf)
            rho = F(g, d)
            theta = rho + (1 + (1 + delta) * rho) / (sigma - delta)
            lhs = theta * (n + u - 1 - q)
            slack = (u - 1 - delta) - max(lhs, 0)
            if theta >= 1:
                slack = min(slack, F(-1))
            if best is None or slack < best[0]:
                best = (slack, d, p, u, q, g, float(theta))
    return best

if __name__ == '__main__':
    mode = sys.argv[1]
    lo, hi = int(sys.argv[2]), int(sys.argv[3])
    cs = [F(x) for x in sys.argv[4].split(',')] if len(sys.argv) > 4 else [F(1)]
    for n in range(lo, hi + 1):
        for c in cs:
            M = int(c * n * n)
            if M < n * n:
                M = n * n
            spf = spf_table(max(M, 4 * n))
            res = [worst(n, M, dl, mode, spf) for dl in (0, 1)]
            print(n, M, *[(float(r[0]), r[1:6]) if r else None for r in res])
