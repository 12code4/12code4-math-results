# Referee's own implementation of (C1),(C2) from hall17 notes.md text (Lemma R', G, Case 1', Case 2''). mpmath 60 digits.
import sys
from mpmath import mp, mpf, sqrt, cbrt
mp.dps = 60
S = {'D2n': (3, 2, mpf(1)/3, 4, 3, mpf(2)/3), 'D3': (1, 3, mpf(4)/15, 8, 7, mpf(2))}  # ex,q,delta,u,e,P2
def setting(n, c, nm):
    ex, q, d, u, e, P2 = S[nm]; n = mpf(n); M = c*n*n; km = n+ex
    kmin = M/(2*n-1); Lmin = q*(kmin-1); yVmin = q*M/(2*n-1)
    return n, M, km, kmin, Lmin, yVmin
def holds(n, c, nm, T, lam):
    ex, q, d, u, e, P2 = S[nm]; n, M, km, kmin, Lmin, yV = setting(n, c, nm)
    if n < 1000: return False
    sig = sqrt(M/km); X = 1/cbrt(M); eta = min(1/sig, X/(1-X))
    om = min(cbrt((1+1/sig)/M), 1/(cbrt(M)-1))
    _, Ms, kms, _, _, yVs = setting(1000, c, nm)
    ts = (Ms/2000)/kms; bs = yVs/kms
    if bs < mpf(1)/2: return False
    ln = km/(2*n); A0 = 1+eta; A1 = q/kmin
    a0 = km*om**2 + ln*A0**2
    a1 = 1 + (2*q-1)*om + 2*ln*A0*A1 - ts/2
    a2 = P2 + q*(q-1)/kmin + ln*A1**2 - bs*(bs-ts)/2
    f = lambda x: a0 + a1*x + a2*x*x
    xm = 1/mpf(T); vals = [f(xm), a0]
    if a2 < 0 and 0 < -a1/(2*a2) < xm: vals.append(f(-a1/(2*a2)))
    if max(vals) >= 1: return False
    tau = M/(2*n); Yh = (T*km - Lmin)*(1+eta)
    if Yh <= 0: return True
    th = tau*(Yh-tau)/(2*M) if Yh >= 2*tau else Yh**2/(8*M)   # Lemma W'' theta
    lam = mpf(lam); U = lam + (1-lam)*u; kap = d*(1-th*(1-lam)) - th*lam; b = e+1-U/2
    if kap <= 0: return False
    lhs = max((e+1)*sqrt(Yh), (U/2)*Yh*M**(-mpf(1)/6) + b*M**(mpf(1)/6))
    return lhs <= kap*sqrt(M)
nm, c, n0, T, lam = sys.argv[1], mpf(eval(sys.argv[2])), int(sys.argv[3]), mpf(eval(sys.argv[4])), eval(sys.argv[5])
p = [holds(x, c, nm, T, lam) for x in (n0, n0+1, 2*n0, 10*n0, 10**4*n0)]
grid = [(mpf(i)/100, l) for i in range(150, 601) for l in (0, 0.25, 0.5, 0.75, 1)]
fail = not any(holds(n0-1, c, nm, Tg, lg) for Tg, lg in grid)
print(nm, sys.argv[2], 'n0', n0, 'pass at n0,n0+1,2n0,10n0,1e4n0:', p, '| n0-1 fails on T 1.50..6.00 x 5 lam:', fail)
