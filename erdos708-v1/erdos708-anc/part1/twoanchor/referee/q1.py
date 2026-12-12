# Referee re-implementation of the finite check (Prop 8 of the two-anchor note).
# Exact rationals throughout. Definitions from the note and paper Part I only.
import sys, math
from fractions import Fraction as Fr
from math import isqrt, gcd

def spf_table(N):
    s = list(range(N+1))
    for i in range(2, isqrt(N)+1):
        if s[i] == i:
            for j in range(i*i, N+1, i):
                if s[j] == j: s[j] = i
    return s
SPF = spf_table(2_000_000)

def primes_below(n):
    return [p for p in range(2, n) if SPF[p] == p]

# ---------- part (a): R1(n) ----------
r_m = Fr(57735, 100000); r_p = Fr(577351, 1000000); k_m = Fr(866025, 1000000)
def conds(n, R0, c=2):
    # c = 2: "-1 replaced by -2"; c = 1: paper's R0
    sbar = Fr(isqrt(n * 10**12) + 1, 10**6)   # floor(1e6 sqrt n)+1 over 1e6
    eb = sbar / R0
    if eb > Fr(1, 2): return False
    # (i)
    t = Fr(1, 2) + Fr(3, 2) * eb
    if not (Fr(2, 5) <= t < 1): return False
    if R0 * (r_m - t * (r_p + 1 - k_m)) < c: return False
    # (ii)
    t = Fr(1, 3) + Fr(4, 3) * eb
    if not (6*t*t - 6*t + 1 < 0): return False
    if 2 * R0 * R0 * t * (1 - t) < (c + t * R0)**2: return False
    # (iii)
    for p in primes_below(n):
        if p < 3: continue
        t = Fr(1, p) + (1 + Fr(1, p)) * eb
        okII = (Fr(1, p) <= t < Fr(3, 4)) and 4 * R0 * R0 * t * (1 - t) >= p * (c + t * R0)**2
        okI = p - t * n - c >= 0
        if not (okII or okI): return False
    return True

def R_least(n, c=2):
    R = n
    while not conds(n, R, c): R += 1
    return R

# ---------- admissible d, gamma, theta ----------
def proper_divisors(d):
    # all divisors < d
    divs = [1]
    x = d
    while x > 1:
        p = SPF[x]; e = 0
        while x % p == 0: x //= p; e += 1
        divs = [a * p**k for a in divs for k in range(e+1)]
    return sorted(q for q in divs if q < d)

def admissible(n, M):
    # d = p*u, p = least prime of d, p <= u <= n-1, d > Y = M/n, u <= q_d = floor(M/d)
    out = []
    # d > M/n  <=> d*n > M ; also u <= M/d => d*u <= M, u >= p so d <= M^(2/3)-ish
    dmin = M // n + 1
    d = dmin
    while True:
        p = SPF[d]; u = d // p
        if d * 2 > M and p * p * p > M:   # rough stop: need p<=u, d*u<=M -> d^{3/2}<=M
            pass
        if d * isqrt(d) > M + 2 * d: break   # d*sqrt(d) > M  => u >= sqrt d > M/d >= q_d
        if p <= u <= n - 1 and u <= M // d and d * n > M:
            out.append(d)
        d += 1
    return out

def gamma(d, M):
    for g in reversed(proper_divisors(d)):
        if 2 * g * g <= M and (2 * g != d or 3 * g * g <= M):
            return g
    return None

def theta_of(d, n, M):
    Yf = M // n
    sigma = isqrt(Yf + 1)
    if sigma * sigma < Yf + 1: sigma += 1
    g = gamma(d, M)
    rho = Fr(g, d)
    return rho + (1 + rho) / sigma

def Q1(d, n, M):
    p = SPF[d]; u = d // p; q = M // d
    th = theta_of(d, n, M)
    if not th < 1: return False
    if q - u + 2 <= n - 1:
        return th * (n - q + u - 3) <= u - 2
    return True

def knap(items, k):
    # items: list of (w, cap), fractional knapsack, k >= 0
    tot = Fr(0); rem = Fr(k)
    for w, cap in items:
        if rem <= 0: break
        take = cap if cap <= rem else rem
        tot += w * take; rem -= take
    return tot

def Q1prime(d, n, M, adm, slack_out=None):
    p = SPF[d]; u = d // p; q = M // d
    items = []
    for e in adm:
        if e == d or e % d == 0 or d % e == 0: continue
        L = d * e // gcd(d, e)
        qe = M // e; ue = e // SPF[e]
        w = Fr(-(-M // L), qe)
        items.append((w, qe - ue + 1))
    items.sort(key=lambda t: -t[0])
    # W+ : max over raising one cap by 1 -- computed literally for every e
    def Wplus(k):
        best = knap(items, k)
        seen = set()
        for i, (w, cap) in enumerate(items):
            if w in seen: continue    # same w, same effect irrespective of which item
            seen.add(w)
            it2 = items[:i] + [(w, cap + 1)] + items[i+1:]
            v = knap(it2, k)
            if v > best: best = v
        return best
    mmax = min(q - u + 2, n - 1)
    minslack = None
    for m in range(1, mmax + 1):
        s = q - m - Wplus(n - 1 - m)
        if minslack is None or s < minslack: minslack = s
        if s <= 0:
            if slack_out is not None: slack_out.append(s)
            return False
    if slack_out is not None: slack_out.append(minslack)
    return True

if __name__ == "__main__":
    n0, n1 = int(sys.argv[1]), int(sys.argv[2])
    for n in range(n0, n1 + 1):
        R1 = R_least(n, 2); R0 = R_least(n, 1)
        fails = 0; fails_both = []; nM = 0; minsl = None; minat = None
        for M in range(n * n, R1 * R1):
            nM += 1
            adm = admissible(n, M)
            for d in adm:
                if not Q1(d, n, M):
                    fails += 1
                    sl = []
                    ok = Q1prime(d, n, M, adm, sl)
                    if not ok: fails_both.append((M, d, sl[0]))
                    elif minsl is None or sl[0] < minsl: minsl, minat = sl[0], (M, d)
        print(n, "R0", R0, "R1", R1, "Ms", nM, "Q1fail", fails, "bothfail", len(fails_both),
              "minslackQ1'", minsl, minat, fails_both[:5], flush=True)
