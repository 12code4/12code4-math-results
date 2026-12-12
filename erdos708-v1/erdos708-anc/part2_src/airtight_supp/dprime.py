# Own evaluator of Prop I.5 (row D^{ex}_q), conditions (C1),(C2), real M = c n^2.
import sys
from mpmath import mp, mpf, sqrt, cbrt
mp.dps = 50
NS = 1000
DELTA = {2: mpf(1)/3, 3: mpf(4)/15, 4: mpf(8)/35}
def consts(q, ex, c):
    c = mpf(c)
    ts = c*NS/(2*(NS+ex)); bs = q*c*NS**2/((2*NS-1)*(NS+ex))
    return ts, bs
def ok(n, q, ex, c, T, lam, M=None, detail=False):
    c = mpf(c); n = mpf(n)
    if M is None: M = c*n*n
    ts, bs = consts(q, ex, c)
    kmax = n+ex; yo = M/(2*n-1); kmin = yo; Lmin = q*(yo-1); ln = kmax/(2*n)
    sig = sqrt(M/kmax); X = 1/cbrt(M); eta = min(1/sig, X/(1-X))
    om = min(cbrt((1+1/sig)/M), 1/(cbrt(M)-1))
    A0 = 1+eta; A1 = q/kmin; P2 = mpf(q*(q-1))/3
    a0 = kmax*om**2 + ln*A0**2
    a1 = 1 + (2*q-1)*om + 2*ln*A0*A1 - ts/2
    a2 = P2 + q*(q-1)/kmin + ln*A1**2 - bs*(bs-ts)/2
    T = mpf(T); lam = mpf(lam)
    f = lambda x: a0+a1*x+a2*x*x
    sup = max(a0, f(1/T))
    if a2 < 0:
        xv = -a1/(2*a2)
        if 0 < xv < 1/T: sup = max(sup, f(xv))
    c1 = (bs >= mpf(1)/2) and sup < 1
    u = 2**q; e = 2**q-1; U = lam+(1-lam)*u; b = e+1-U/2
    Yh = (T*kmax-Lmin)*(1+eta)
    if Yh <= 0: c2 = True
    else:
        tau = M/(2*n)
        Psi = tau*(Yh-tau) if Yh >= 2*tau else Yh*Yh/4
        th = Psi/(2*M); kap = DELTA[q]*(1-th*(1-lam)) - th*lam
        c2 = kap > 0 and max((e+1)*sqrt(Yh), U/2*Yh/M**(mpf(1)/6) + b*M**(mpf(1)/6)) <= kap*sqrt(M)
    if detail: return c1, c2, sup, bs
    return c1 and c2
def grid(q):
    Tmax = 600 if q == 4 else 500
    return [(mpf(t)/100, mpf(l)/4) for t in range(200, Tmax+1) for l in range(5)]
def passes(n, q, ex, c, G=None):
    G = G or grid(q)
    # C1 independent of lam: prefilter
    for (T, lam) in G:
        if ok(n, q, ex, c, T, lam): return (T, lam)
    return None
def thresh(q, ex, c, lo=1000, hi=10**14):
    G = grid(q)
    if passes(lo, q, ex, c, G): return lo, passes(lo, q, ex, c, G)
    if not passes(hi, q, ex, c, G): return None
    while hi-lo > 1:
        mid = (lo+hi)//2
        if passes(mid, q, ex, c, G): hi = mid
        else: lo = mid
    return hi, passes(hi, q, ex, c, G)
if __name__ == "__main__":
    q, ex = int(sys.argv[1]), int(sys.argv[2]); c = mpf(sys.argv[3]) if '/' not in sys.argv[3] else mpf(sys.argv[3].split('/')[0])/mpf(sys.argv[3].split('/')[1])
    if len(sys.argv) > 4:
        n = int(sys.argv[4]); print(n, passes(n, q, ex, c), passes(n-1, q, ex, c))
    else:
        print(q, ex, sys.argv[3], thresh(q, ex, c))
