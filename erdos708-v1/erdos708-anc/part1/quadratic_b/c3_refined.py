"""Refined per-modulus condition Q'_d (note quadratic-b-claude-2026-12-04.md, Section 5b), exact.

For n, M and an admissible d (same superset as c3cond.worst: d = p*u, p = P^-(d) <= u <= n-1,
d > M/n, u <= q_d = floor(M/d)), let E(d) be the admissible e != d with d not| e and e not| d,
w_e = ceil(M/lcm(d,e)) / q_e, cap_e = q_e - u_e + 1, and W_d(k) the fractional-knapsack maximum of
sum w_e m_e subject to sum m_e <= k, 0 <= m_e <= cap_e.  Q'_d:
    m + W_d(n - m) < q_d   for every integer 1 <= m <= min(q_d - u_d + 1, n).
Q_d implies Q'_d (each w_e < theta_d).  Usage: python3 c3_refined.py NLO NHI
For each n: R0 from c3_lown; every M in [n^2, R0^2): count d failing Q_d, and d failing Q'_d.
"""
import sys
from fractions import Fraction as F
from math import gcd, isqrt
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from c3cond import spf_table, gamma
from c3_lown import analytic_ok

def admissible(n, M, spf):
    out = []
    for u in range(2, n):
        for p in range(2, min(u, spf[u]) + 1):
            if spf[p] != p: continue
            d = p * u
            if d * n <= M: continue
            q = M // d
            if q < u: continue
            out.append((d, p, u, q))
    return out

def qd_slack(n, M, d, p, u, q, spf):
    Yf = M // n
    sigma = isqrt(Yf + 1)
    if sigma * sigma < Yf + 1: sigma += 1
    rho = F(gamma(d, u, p, M, 'exact', spf), d)
    th = rho + (1 + rho) / sigma
    if th >= 1: return F(-1)
    return (u - 1) - max(th * (n + u - 1 - q), 0)

def qprime(n, M, d, u, q, adm):
    items = []
    for (e, pe, ue, qe) in adm:
        if e == d or e % d == 0 or d % e == 0: continue
        L = d * e // gcd(d, e)
        w = F(-(-M // L), qe)
        if w > 0: items.append((w, qe - ue + 1))
    items.sort(reverse=True)
    def W(k):
        tot = F(0)
        for w, c in items:
            if k <= 0: break
            t = min(c, k); tot += w * t; k -= t
        return tot
    worst = None
    for m in range(1, min(q - u + 1, n) + 1):
        s = q - (m + W(n - m))          # need > 0
        if worst is None or s < worst: worst = s
    return worst

if __name__ == '__main__':
    lo, hi = int(sys.argv[1]), int(sys.argv[2])
    for n in range(lo, hi + 1):
        R0 = n
        while not analytic_ok(n, R0): R0 += 1
        spf = spf_table(R0 * R0 + 1)
        failQ = 0; failQp = []; leastp = None
        for M in range(n * n, R0 * R0):
            adm = admissible(n, M, spf)
            for (d, p, u, q) in adm:
                if qd_slack(n, M, d, p, u, q, spf) >= 0: continue
                failQ += 1
                s = qprime(n, M, d, u, q, adm)
                if leastp is None or s < leastp[0]: leastp = (s, M, d)
                if s <= 0: failQp.append((M, d))
        Ms = sorted({M for M, d in failQp})
        print(n, 'R0', R0, '(M,d) failing Q_d:', failQ, '| failing Qprime_d:', len(failQp),
              'M range', (Ms[0], Ms[-1]) if Ms else None, 'd', sorted({d for M, d in failQp}),
              '| least Qprime slack where Q_d fails', None if leastp is None else (float(leastp[0]),) + leastp[1:])
