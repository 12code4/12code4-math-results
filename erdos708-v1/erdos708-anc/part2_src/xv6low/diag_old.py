# Diagnostic (floats): why S23's XV6 fails at n0-1.  For each lam: least grid T where (XV-C1) holds, and the
# (XV-C2) sides there; plus the decomposition of f(1/T).  Not part of any proof.
import sys, math
N0 = {'99/100': 241, '95/100': 270, '9/10': 312, '85/100': 367, '4/5': 429, '77/100': 479, '3/4': 516, '7/10': 617, '2/3': 712}
for s, n0 in N0.items():
    c = eval(s); n = n0 - 1
    M = c*n*n; sig = math.sqrt(M/n); M3 = M**(1/3); X = 1/M3
    eta = min(1/sig, X/(1-X)); om = min(((1+1/sig)/M)**(1/3), 1/(M3-1)); A0 = 1+eta; tau = M/(2*n)
    kmin = M/(2*n-1); a0 = n*om*om + A0*A0/2; a1 = 1+om+A0/kmin-c/4; a2 = 1/(2*kmin*kmin)
    f = lambda T: a0 + a1/T + a2/T/T
    T1 = next(i/100 for i in range(110, 401) if f(i/100) < 1)
    Ps = lambda Z: tau*(Z-tau) if Z >= 2*tau else Z*Z/4
    out = []
    for lam in (0, .25, .5, .75, 1):
        Lmin = kmin-1; Yh = (T1*n-Lmin)*(1+eta); dl = (1+lam)/2; rho = lam/dl; U = 2-lam; b = 1+lam/2
        Zh = max((T1*n-L)*(1+eta)+2*rho*(L+1) for L in (Lmin, n-1)); th = Ps(Zh)/(2*M); kap = dl*(1-th)
        m6 = math.sqrt(M3); e1 = 2*math.sqrt(Yh); e2 = U/2*Yh/m6 + b*m6; R = kap*math.sqrt(M)
        out.append('lam=%s: theta=%.3f kappa*sqrtM=%.2f r=1 branch %.2f, r=YM^-1/3 branch %.2f' % (lam, th, R, e1, e2))
    print('c=%s n=%d: C1 needs T>=%.2f (f(1/T)=%.4f: unit n w\'^2=%.3f, A0^2/2=%.3f, a1/T=%.3f [a1=%.3f], a2/T^2=%.5f)' % (s, n, T1, f(T1), n*om*om, A0*A0/2, a1/T1, a1, a2/T1/T1))
    for o in out: print('    ', o)
