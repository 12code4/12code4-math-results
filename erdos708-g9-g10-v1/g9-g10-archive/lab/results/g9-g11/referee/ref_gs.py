"""Referee (independent) implementation: GS(L; r) and per-prime window maxima H_p(e; M).
Written from the definition of W'-packing in verify-g7/preprint/main.tex (Def. W').
No lab code imported.

W'-packable at (u,k) rel. L: G | q_1..q_s p_1..p_m, s+m<=k, p_j primes, q_i composite,
sorted decreasingly with floor(L/q_(i)) >= u+i.
For k = 2 we enumerate factorisations G = x*y (x,y >= 1); each factor becomes a prime piece
(allowed iff it is 1 or prime) or a composite piece q, where q may be any composite multiple of
the factor; the conditions are monotone in q, so the least composite multiple suffices
(x composite -> x, x prime -> 2x, x = 1 -> 4).  (A brute-force cross-check over all composite q
is in brute_gs() below.)
"""
import sys
from math import gcd, isqrt


def is_prime(n):
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    for d in range(3, isqrt(n) + 1, 2):
        if n % d == 0:
            return False
    return True


def omega_big(n):
    c, d = 0, 2
    while d * d <= n:
        while n % d == 0:
            n //= d; c += 1
        d += 1
    return c + (1 if n > 1 else 0)


def qmin(x):
    if x == 1:
        return 4
    if is_prime(x):
        return 2 * x
    return x


def comp_ok(qs, L, u):
    qs = sorted(qs, reverse=True)
    return all(L // q >= u + i + 1 for i, q in enumerate(qs))


def packable2(d, L, u):
    """W'-packable at (u,2) relative to L."""
    if omega_big(d) <= 2:          # s = 0, m <= 2 (d=1 included)
        return True
    for x in range(1, d + 1):
        if d % x:
            continue
        y = d // x
        # x composite piece, y prime piece (y=1 or prime)
        if (y == 1 or is_prime(y)) and comp_ok([qmin(x)], L, u):
            return True
        # both composite pieces
        if comp_ok([qmin(x), qmin(y)], L, u):
            return True
    return False


def gs_list(L, r):
    return [d for d in range(1, L + 1) if not packable2(d, L, r)]


def brute_gs(L, r):
    """Brute force: try every composite q (<= L) explicitly."""
    comps = [q for q in range(4, L + 1) if not is_prime(q)]
    c1 = [q for q in comps if L // q >= r + 1]
    out = []
    for d in range(1, L + 1):
        ok = omega_big(d) <= 2
        if not ok:
            for q in c1:                      # s=1 (m<=1)
                g = d // gcd(d, q)
                if g == 1 or is_prime(g):
                    ok = True; break
        if not ok:
            for i, q1 in enumerate(c1):       # s=2, q1 >= q2
                for q2 in c1[:i + 1]:
                    if L // q2 >= r + 2 and (q1 * q2) % d == 0:
                        ok = True; break
                if ok:
                    break
        if not ok:
            out.append(d)
    return out


def vp(x, p):
    c = 0
    while x % p == 0:
        x //= p; c += 1
    return c


def window_vals(p, c, x, M):
    """capped valuations min(v_p(x+i), c) for i = 1..M; x taken mod p^c."""
    m = p ** c
    out = []
    for i in range(1, M + 1):
        t = (x + i) % m
        out.append(c if t == 0 else min(vp(t, p), c))
    return out


def cap_exp(p, e, M):
    K = 0
    while p ** (K + 1) <= M:
        K += 1
    return min(e, K + 1)


def H(p, e, M):
    """max over windows of length M of the least number of elements whose
    min(v_p, e) sum to >= e.  Window residues x mod p^c, c = min(e, K+1)
    (the single possible multiple of p^(K+1) can be given valuation exactly K+1;
    more valuation only helps the cover)."""
    if e <= 0:
        return 0
    c = cap_exp(p, e, M)
    best = 0
    for x in range(p ** c):
        v = sorted(window_vals(p, c, x, M), reverse=True)
        s, k = 0, 0
        while s < e:
            if k >= len(v) or v[k] == 0:
                k = 10 ** 9; break
            s += v[k]; k += 1
        best = max(best, k)
    return best


if __name__ == "__main__":
    pass
