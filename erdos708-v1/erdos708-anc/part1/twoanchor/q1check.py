"""Finite checks for the two-anchor theorem (h <= 2n-2 for M >= n^2, n >= 15).
Note: notes/two-anchor-2n-2-claude-2026-12-06.md.  Self-contained, exact rationals.

Condition Q1_d (surplus 1 phantom, budget B = n-1), for admissible d = p*u at (n, M):
  theta_d < 1, and
  if q-u+2 <= n-1:   theta_d*(n-q+u-3) <= u-2
  (if q-u+2 > n-1 it holds automatically because n-1 < q).
Knapsack fallback Q1'_d:
  m + W+(n-1-m) < q for every integer 1 <= m <= min(q-u+2, n-1),
  where W+(k) = max( W(k), max_i W_i(k) ), W the fractional knapsack over E(d) with weights
  w_e = ceil(M/lcm(d,e))/q_e and caps q_e-u_e+1, and W_i the same with cap_i raised by 1.

(a) R1(n): least R >= n such that the case bounds of Lemma C3 with "-1" replaced by "-2"
    (i.e. Phi >= 1) hold at M = R^2 (rational enclosures as in the paper's Prop. computer).
(b) every M in [n^2, R1(n)^2), every admissible d: Q1_d or Q1'_d.
(c) analytic tail n >= 169: exact constants.
Usage: python3 q1check.py NLO NHI     (prints per-n line; final ALL PASS / FAIL)
       python3 q1check.py tail
"""
import sys
from fractions import Fraction as F
from math import isqrt, gcd

def spf_table(N):
    s = list(range(N + 1))
    i = 2
    while i * i <= N:
        if s[i] == i:
            for j in range(i * i, N + 1, i):
                if s[j] == j: s[j] = i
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

def gamma(d, M, spf):
    """largest proper divisor g of d with 2g^2 <= M, and 3g^2 <= M if g = d/2"""
    best = 1
    for g in divisors(d, spf):
        if g >= d: continue
        ok = (3 * g * g <= M) if 2 * g == d else (2 * g * g <= M)
        if ok and g > best: best = g
    return best

def isprime(p):
    return p > 1 and all(p % k for k in range(2, isqrt(p) + 1))

def sqrt_hi(n, D=10 ** 6):
    return F(isqrt(n * D * D) + 1, D)

S3LO, S3HI, H2LO = F(57735, 100000), F(577351, 1000000), F(866025, 1000000)
assert (S3LO ** 2) * 3 < 1 < (S3HI ** 2) * 3 and (H2LO * 2) ** 2 < 3

def analytic_ok(n, R, c=2):
    """case bounds give Phi >= c-1 at M = R^2 (c = 2: Phi >= 1)"""
    e = sqrt_hi(n) / R
    if e > F(1, 2): return False
    th = F(1, 2) + F(3, 2) * e
    if not (F(2, 5) <= th < 1): return False
    if R * (S3LO - th * (S3HI + 1 - H2LO)) - c < 0: return False
    th = F(1, 3) + F(4, 3) * e
    if not (6 * th * th - 6 * th + 1 < 0): return False
    if 2 * R * R * th * (1 - th) < (c + th * R) ** 2: return False
    for p in range(3, n):
        if not isprime(p): continue
        th = F(1, p) + (1 + F(1, p)) * e
        okII = F(1, p) <= th < F(3, 4) and 4 * R * R * th * (1 - th) >= p * (c + th * R) ** 2
        okI = p - th * n - c >= 0
        if not (okII or okI): return False
    return True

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

def q1_slack(n, M, d, u, q, spf):
    Yf = M // n
    sigma = isqrt(Yf + 1)
    if sigma * sigma < Yf + 1: sigma += 1
    rho = F(gamma(d, M, spf), d)
    th = rho + (1 + rho) / sigma
    if th >= 1: return F(-1)
    if q - u + 2 > n - 1:
        return F(q - (n - 1))          # > 0 automatically
    return (u - 2) - th * (n - q + u - 3)

def q1prime_slack(n, M, d, u, q, adm):
    items = []
    for (e, pe, ue, qe) in adm:
        if e == d or e % d == 0 or d % e == 0: continue
        L = d * e // gcd(d, e)
        w = F(-(-M // L), qe)
        if w > 0: items.append((w, qe - ue + 1))
    items.sort(reverse=True)
    def W(k, its):
        tot = F(0)
        for w, c in its:
            if k <= 0: break
            t = min(c, k); tot += w * t; k -= t
        return tot
    worst = None
    for m in range(1, min(q - u + 2, n - 1) + 1):
        k = n - 1 - m
        val = W(k, items)
        for i in range(len(items)):
            its = list(items); its[i] = (items[i][0], items[i][1] + 1)
            val = max(val, W(k, its))
        sl = q - (m + val)
        if worst is None or sl < worst: worst = sl
    return worst

def K(l, e, c):
    return (l + 1 + e) * (3 - l - 5 * e) - 4 * e * (1 + e) * (1 + (1 + e) / l) - l * (2 * c * e * (l + 1 + e) + c * c * l * e * e)

def tail():
    ok = True
    l0, e0 = F(9, 5), F(1, 13)
    k1 = K(l0, e0, 2); print('K2(9/5,1/13) =', k1, float(k1)); ok &= k1 >= 0
    # K2(3e,e) = 5/3 - 8e/3 - 148e^2/3 - 48e^3 - 36e^4 (decreasing in e)
    for e in [F(1, 13), F(1, 20), F(1, 1000)]:
        assert K(3 * e, e, 2) == F(5, 3) - F(8, 3) * e - F(148, 3) * e ** 2 - 48 * e ** 3 - 36 * e ** 4
    k2 = K(3 * e0, e0, 2); print('K2(3/13,1/13) =', k2, float(k2)); ok &= k2 >= 0
    cI = 13 * (l0 - 1 / l0 - 1) - 1 / l0 - 1; print('Case I bound at lambda=9/5, sqrt n=13:', cI); ok &= cI >= 1
    a2 = 169 * (S3LO - (F(1, 2) + F(3, 2) * e0) * (S3HI + 1 - H2LO)) - 1
    print('Case 2a bound at R=n=169 (theta = 1/2+3/2*eta):', float(a2)); ok &= a2 >= 1
    th = F(1, 3) + F(4, 3) * e0
    ok2b = 2 * 169 * 169 * th * (1 - th) >= (2 + th * 169) ** 2 and 6 * th * th - 6 * th + 1 < 0
    print('Case 2b at R=n=169:', ok2b); ok &= ok2b
    print('TAIL', 'PASS' if ok else 'FAIL')

if __name__ == '__main__':
    if sys.argv[1] == 'tail':
        tail(); sys.exit()
    lo, hi = int(sys.argv[1]), int(sys.argv[2])
    allok = True
    for n in range(lo, hi + 1):
        R1 = n
        while not analytic_ok(n, R1): R1 += 1
        spf = spf_table(R1 * R1 + 1)
        nQ = nQp = 0; leastQ = leastQp = None
        for M in range(n * n, R1 * R1):
            adm = admissible(n, M, spf)
            for (d, p, u, q) in adm:
                s = q1_slack(n, M, d, u, q, spf)
                if leastQ is None or s < leastQ[0]: leastQ = (s, M, d)
                if s >= 0: continue
                nQ += 1
                sp = q1prime_slack(n, M, d, u, q, adm)
                if leastQp is None or sp < leastQp[0]: leastQp = (sp, M, d)
                if sp <= 0: nQp += 1
        ok = nQp == 0
        allok &= ok
        fmt = lambda t: None if t is None else (str(t[0]), t[1], t[2])
        print(n, 'R1', R1, 'M checked', R1 * R1 - n * n, 'Q1 fails', nQ, 'Q1prime fails', nQp,
              'least Q1 slack', fmt(leastQ), 'least Q1prime slack', fmt(leastQp), 'PASS' if ok else 'FAIL', flush=True)
    print('ALL PASS' if allok else 'SOME FAIL', lo, hi)
