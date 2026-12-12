# Referee's own check of D2n5 (hall18 notes §4): Case 1' with V-V term (1/2 + 1/kmin)x^2, N*=500; hybrid Case 2 (C2h).
import sys
from mpmath import mp, mpf, sqrt, cbrt
mp.dps = 60
NS = 500; q = 2; dmin = mpf(1)/3; u = 4; e = 3
def base(n, c):
    n = mpf(n); M = c*n*n; km = n + 3; kmin = M/(2*n-1)
    return n, M, km, kmin, 2*(kmin-1), 2*M/(2*n-1)
def theta(Z, tau, M): return tau*(Z-tau)/(2*M) if Z >= 2*tau else Z*Z/(8*M)
def ok(n, c, T, lam):
    if n < NS: return False
    n, M, km, kmin, Lmin, yVmin = base(n, c)
    sig = sqrt(M/km); X = 1/cbrt(M); eta = min(1/sig, X/(1-X))
    om = min(cbrt((1+1/sig)/M), 1/(cbrt(M)-1))
    ns, Ms, kms, _, _, yVs = base(NS, c); ts = (Ms/(2*ns))/kms; bs = yVs/kms
    if bs < mpf(1)/2: return False
    ln = km/(2*n); A0 = 1+eta; A1 = q/kmin
    a0 = km*om**2 + ln*A0**2
    a1 = 1 + (2*q-1)*om + 2*ln*A0*A1 - ts/2
    a2 = mpf(1)/2 + 1/kmin + q*(q-1)/kmin + ln*A1**2 - bs*(bs-ts)/2
    xm = 1/mpf(T); vals = [a0, a0+a1*xm+a2*xm*xm]
    if a2 < 0 and 0 < -a1/(2*a2) < xm: xv = -a1/(2*a2); vals.append(a0+a1*xv+a2*xv*xv)
    if max(vals) >= 1: return False
    lam = mpf(lam); tau = M/(2*n)
    dl = lam + (1-lam)*dmin; rho = lam/dl
    E = lam*(1+q) + (1-lam)*(e+1); U = lam + (1-lam)*u; b = E - U/2
    Yh = (T*km - Lmin)*(1+eta)
    if Yh <= 0: return True
    Z = max((T*km - y + 2)*(1+eta) + 2*rho*y for y in (M/n, mpf(5)/4*(km+2)))
    kap = dl*(1 - theta(Z, tau, M))
    if kap <= 0: return False
    lhs = max(E*sqrt(Yh), (U/2)*Yh*M**(-mpf(1)/6) + b*M**(mpf(1)/6))
    return lhs <= kap*sqrt(M)
c, n0, T, lam = mpf(eval(sys.argv[1])), int(sys.argv[2]), mpf(eval(sys.argv[3])), eval(sys.argv[4])
p = [ok(x, c, T, lam) for x in (n0, n0+1, 2*n0, 10*n0, 10**7)]
fail = not any(ok(n0-1, c, mpf(i)/100, l) for i in range(150, 601) for l in (0, 0.25, 0.5, 0.75, 1))
print('D2n5', sys.argv[1], 'n0', n0, 'pass n0,n0+1,2n0,10n0,1e7:', p, '| n0-1 fails on T 1.50..6.00 x 5 lam:', fail)
