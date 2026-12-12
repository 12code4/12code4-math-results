"""Referee bounds for Theorem H (p -> infinity, window-2 automaton).

C(0) = sum_m p_{2m}(0): exact-ish head (numpy longdouble convolution over dimensions,
positive terms only, plus an explicit relative safety margin) + rigorous tail
sum_{m>M} min(m!/d^m, 2(pi d/(16 m))^{d/2}) evaluated in mpmath interval arithmetic,
with an integral bound beyond M2.  Also an 'ideal' C(0) by quadrature (non-rigorous)."""
import sys, math
from fractions import Fraction
import numpy as np
import mpmath as mp
from mpmath import iv
from counts import all_counts

def srw_return_probs(d, M):
    """p_{2m}(0), m=0..M, in longdouble, via p^{(k)}_n = sum_j Bin(n,j;1/k) p1_j p^{(k-1)}_{n-j}."""
    L = np.longdouble
    nmax = 2 * M
    p1 = np.zeros(nmax + 1, dtype=L)
    p1[0] = 1
    for n in range(2, nmax + 1, 2):
        p1[n] = p1[n - 2] * L(n - 1) / L(n)   # C(n,n/2)/2^n recurrence
    pk = p1.copy()
    for k in range(2, d + 1):
        q = L(1) / L(k)
        new = np.zeros(nmax + 1, dtype=L)
        for n in range(0, nmax + 1, 2):
            # binomial pmf Bin(n, j; q), j=0..n via recurrence
            j = np.arange(n + 1)
            pmf = np.empty(n + 1, dtype=L)
            pmf[0] = (1 - q) ** n
            if n:
                ratio = (L(n) - j[:-1].astype(L)) / (j[1:].astype(L)) * (q / (1 - q))
                pmf[1:] = pmf[0] * np.cumprod(ratio)
            js = j[::2]
            new[n] = np.sum(pmf[js] * p1[js] * pk[n - js])
        pk = new
    return pk[::2]

def tail_bound(d, M, M2):
    iv.dps = 30
    s = iv.mpf(0)
    lf = iv.mpf(1)  # m!/d^m computed incrementally
    for m in range(1, M2 + 1):
        lf = lf * m / d
        if m > M:
            b2 = 2 * (iv.pi * d / (16 * m)) ** (iv.mpf(d) / 2)
            s += min(lf, b2, key=lambda v: v.b)
    # m > M2: integral bound of the decreasing 2(pi d/16)^{d/2} m^{-d/2}
    s += 2 * (iv.pi * d / 16) ** (iv.mpf(d) / 2) * iv.mpf(M2) ** (1 - iv.mpf(d) / 2) / (iv.mpf(d) / 2 - 1)
    return s.b

def C0_upper(d, M, M2=None):
    p = srw_return_probs(d, M)
    head = mp.mpf(str(np.sum(p[::-1])))   # summed small-to-large
    head *= (1 + mp.mpf('1e-15'))            # safety margin for longdouble rounding
    return head + tail_bound(d, M, M2 or 50 * M)

def C0_ideal(d):
    mp.mp.dps = 30
    return mp.quad(lambda s: mp.exp(-s) * mp.besseli(0, s / d) ** d, [0, 10, 100, 1000, mp.inf])

def lower_bound(d, N, C0):
    mp.mp.dps = 40
    cnt = all_counts(d, N)
    z = Fraction(1, 2 * d - 1)
    Lsum = sum(Fraction(cnt['L'][n]) * z**n for n in range(N + 1))
    RN = mp.mpf(2 * d - 2) / (2 * d - 1) * C0 - mp.mpf(Lsum.numerator) / Lsum.denominator
    W = {}
    for k in ('SS', 'ST', 'TS', 'TT_x', 'TT_-x', 'TT_new'):
        s = sum(Fraction(cnt[k][n]) * z**n for n in range(N + 1))
        W[k] = mp.mpf(s.numerator) / s.denominator + RN
    gamma = max(W['SS'], W['TT_x'], W['TT_-x'], W['TT_new'], mp.sqrt(W['ST'] * W['TS']))
    return (2 * d - 1) / gamma, W, RN

if __name__ == '__main__':
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 16
    for d, M in [(8, 2000), (10, 1000), (12, 600), (25, 300), (65, 200)]:
        Cu = C0_upper(d, M)
        Ci = C0_ideal(d)
        mu_r, W, RN = lower_bound(d, N, Cu)
        mu_i, _, _ = lower_bound(d, N, Ci)
        print(f"d={d} M={M} C0_up={mp.nstr(Cu,18)} C0_quad={mp.nstr(Ci,18)} R_N={mp.nstr(RN,6)}")
        print("   W:", {k: mp.nstr(v, 15) for k, v in W.items()})
        print(f"   mu >= {mp.nstr(mu_r, 16)} (rigorous-ish)   ideal(exact C0) {mp.nstr(mu_i, 16)}")
