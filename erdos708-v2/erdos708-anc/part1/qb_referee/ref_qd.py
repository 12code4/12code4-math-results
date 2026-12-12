"""Referee: independent check of Lemma C3 reduction (Q_d for every admissible d).
Part A: closed-form case bounds (2a, 2b, II, I) of the note evaluated at R0 with mpmath (60 digits),
        R0 = least integer R >= n at which all hold (each bound nondecreasing in R).
Part B: exact integer check of Q_d for every admissible d at every M in [n^2, R0^2 - 1].
Usage: python3 ref_qd.py nlo nhi            -> parts A and B
       python3 ref_qd.py full n Mlo Mhi      -> part B only on [Mlo, Mhi]"""
import sys
from math import isqrt
import mpmath as mp
mp.mp.dps = 60

def spf_table(N):
    s = list(range(N+1))
    for i in range(2, isqrt(N)+1):
        if s[i] == i:
            for j in range(i*i, N+1, i):
                if s[j] == j: s[j] = i
    return s
SPF = spf_table(200000)
def primes_upto(N): return [q for q in range(2, N+1) if SPF[q] == q]

def divisors(d):
    ds = [1]; m = d
    while m > 1:
        q = SPF[m]; e = 0
        while m % q == 0: m //= q; e += 1
        ds = [x*q**k for x in ds for k in range(e+1)]
    return sorted(ds)

def gamma(d, M):
    for g in reversed(divisors(d)[:-1]):
        if 2*g*g <= M and (2*g != d or 3*g*g <= M): return g
    return None

def ceil_sqrt(k):
    s = isqrt(k); return s if s*s == k else s+1

def check_M(n, M):
    """returns (min slack as Fraction-free tuple, worst d) ; slack = (u-1)*den - num*(n-q+u-1) over den, and theta<1 flag"""
    Yf = M // n; sigma = ceil_sqrt(Yf + 1)
    worst = None
    d = Yf + 1
    while d*d*d <= M*M:
        p = SPF[d]
        if p != d:
            u = d // p; q = M // d
            if p <= u <= n-1 and u <= q:
                g = gamma(d, M)
                num = g*sigma + d + g; den = d*sigma
                if num >= den: return ('theta>=1', d)
                slack = (u-1)*den - num*(n-q+u-1)   # >= 0 iff Q_d ; true slack = slack/den
                val = mp.mpf(slack)/den
                if worst is None or val < worst[0]: worst = (val, d)
        d += 1
    return worst

def partA_ok(n, R):
    R = mp.mpf(R); sn = mp.sqrt(n); eps = sn/R; s3 = mp.sqrt(3)
    # 2a
    t = mp.mpf(1)/2 + mp.mpf(3)/2*eps
    if not (mp.mpf(2)/5 <= t < 1): return False, '2a-dom'
    if R*(1/s3 - t*(1/s3 + 1 - s3/2)) - 1 < 0: return False, '2a'
    # 2b
    t = mp.mpf(1)/3 + mp.mpf(4)/3*eps
    if not (t < (3+s3)/6): return False, '2b-dom'
    if R*(mp.sqrt(2*t*(1-t)) - t) - 1 < 0: return False, '2b'
    for p in primes_upto(n-1):
        if p < 3: continue
        t = mp.mpf(1)/p + (1 + mp.mpf(1)/p)*eps
        ok2 = t < mp.mpf(3)/4 and R*(2*mp.sqrt(t*(1-t)/p) - t) - 1 >= 0
        ok1 = t < 1 and p - t*n - 1 >= 0
        if not (ok1 or ok2): return False, 'p=%d' % p
    return True, ''

if __name__ == '__main__':
    if sys.argv[1] == 'full':
        n, lo, hi = map(int, sys.argv[2:5]); worst = None
        for M in range(lo, hi+1):
            w = check_M(n, M)
            if w is None: continue
            if isinstance(w[0], str): print('THETA FAIL', n, M, w); continue
            if worst is None or w[0] < worst[0]: worst = (w[0], M, w[1])
        print('n=%d M in [%d,%d]: least slack %s at M=%d d=%d' % (n, lo, hi, mp.nstr(worst[0], 8), worst[1], worst[2]))
        sys.exit()

    nlo, nhi = int(sys.argv[1]), int(sys.argv[2])
    for n in range(nlo, nhi+1):
        R = n
        while True:
            ok, why = partA_ok(n, R)
            if ok: break
            R += 1
        fails = []; worst = None
        for M in range(n*n, R*R):
            w = check_M(n, M)
            if w is None: continue
            if isinstance(w[0], str) or w[0] < 0: fails.append(M if isinstance(w[0], str) else (M, w[1], mp.nstr(w[0], 6)))
            elif worst is None or w[0] < worst[0]: worst = (w[0], M, w[1])
        fm = [f if isinstance(f, int) else f[0] for f in fails]
        print('n=%d R0=%d (%.3fn) #M=%d fails=%d%s%s' % (n, R, R/n, R*R-n*n, len(fails),
              (' range [%d,%d] e.g. %s' % (min(fm), max(fm), fails[0])) if fails else '',
              (' least slack %s (M=%d,d=%d)' % (mp.nstr(worst[0], 6), worst[1], worst[2])) if worst else ''))
