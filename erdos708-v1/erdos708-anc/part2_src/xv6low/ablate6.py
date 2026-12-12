# Ablation (floats, NOT certified; diagnostic only): last failing n in [8, 800) for variants of the XV row on the
# S23 grid (T = 1.10..4.00 step 0.01, lam in {0, 1/4, 1/2, 3/4, 1}).
#   S23      : S23's (XV-C1) + (XV-C2)
#   C1J+C2old: Case 1 with only the Lemma-J-style coupling (r < nu(B - y), Y < A(B - y)), S23 Case 2
#   C1C+C2old: Lemma C1C (chord) + S23 Case 2
#   C1C+C2P  : Lemma C1C + Lemma C2P (= Prop XV7)
# usage: ablate6.py c [c ...]
import math, sys
def base(n, c):
    M = c*n*n; sig = math.sqrt(M/n); Mc = M**(1/3); X = 1/Mc
    eta = min(1/sig, X/(1-X)); w = min(((1+1/sig)/M)**(1/3), 1/(Mc-1))
    return M, sig, Mc, X, eta, w
def Psi(Z, tau): return tau*(Z-tau) if Z >= 2*tau else Z*Z/4
def qsup(P0, P1, P2, T, ks):
    best = 0
    for k in ks:
        f = lambda x: k*P0 + P1*x + P2*x*x/k
        c = [f(0), f(1/T)]
        if P2 < 0:
            v = -P1*k/(2*P2)
            if 0 < v < 1/T: c.append(f(v))
        best = max(best, max(c))
    return best
def C1old(n, c, T):
    M, sig, Mc, X, eta, w = base(n, c); kmin = M/(2*n-1); A0 = 1+eta
    a0 = n*w*w + A0*A0/2; a1 = 1 + w + A0/kmin - c/4; a2 = 1/(2*kmin*kmin); x = 1/T
    return max(a0, a0+a1*x+a2*x*x) < 1
def C1J(n, c, T):
    M, sig, Mc, X, eta, w = base(n, c); A = 1+eta; nu = min(w, A*X); ym = M/(2*n-1); d = ym-1; tau = M/(2*n)
    P0 = nu*nu + A*A/(2*n); P1 = 1 - 2*d*nu*nu + nu + (A*(2*ym-tau) - 2*d*A*A)/(2*n)
    P2 = nu*nu*d*d - nu*d + (A*A*d*d - A*d*(2*ym-tau))/(2*n)
    return qsup(P0, P1, P2, T, (ym, n)) < 1
def C1C(n, c, T):
    M, sig, Mc, X, eta, w = base(n, c); A = 1+eta; ym = M/(2*n-1); d = ym-1; tau = M/(2*n)
    if (T-1)*(1-w) < 1 or Mc > d or A > 2: return False
    for t in (tau, Mc):
        P0 = A*A/t**2 + A*A*t/M; P1 = 1 - 2*d*A*A/t**2 + A/t + A*t*(2*ym - t - 2*d*A)/M
        P2 = A*A*d*d/t**2 - A*d/t + A*d*t*(A*d - 2*ym + t)/M
        if qsup(P0, P1, P2, T, (ym, n)) >= 1: return False
    return True
def C2common(n, c, T, lam):
    M, sig, Mc, X, eta, w = base(n, c); tau = M/(2*n); Lmin = M/(2*n-1)-1
    Yh = (T*n-Lmin)*(1+eta); dl = (1+lam)/2; rho = lam/dl; U = 2-lam; b = 1+lam/2
    Zh = max((T*n-L)*(1+eta)+2*rho*(L+1) for L in (Lmin, n-1)); th = Psi(Zh, tau)/(2*M)
    return M, Mc, tau, Lmin, Yh, Zh, th, dl, U, b
def C2old(n, c, T, lam):
    M, Mc, tau, Lmin, Yh, Zh, th, dl, U, b = C2common(n, c, T, lam)
    if Lmin >= n-1: return True
    kap = dl*(1-th)
    if kap <= 0: return False
    m6 = math.sqrt(Mc)
    return max(2*math.sqrt(Yh), U/2*Yh/m6 + b*m6) <= kap*math.sqrt(M)
def C2P(n, c, T, lam):
    M, Mc, tau, Lmin, Yh, Zh, th, dl, U, b = C2common(n, c, T, lam)
    if Lmin >= n-1: return True
    if th >= 1: return False
    sM = math.sqrt(M); kap = dl*(1-th)
    G = lambda u: dl*(sM*u - Zh*u**3/(2*sM) + u**5/(2*sM)) - U/2*Yh - b*u*u
    Gt = lambda u: kap*sM*u - U/2*Yh - b*u*u
    lo = Mc**0.5; hi = math.sqrt(min(tau, Yh/2))
    if lo > hi or kap*sM < 2*math.sqrt(min(tau, Yh)): return False
    u1 = max(lo, min(hi, math.sqrt(0.3*Zh)))
    v = [G(lo), G(u1)] + ([Gt(u1), Gt(hi)] if u1 < hi else []) + ([Gt(math.sqrt(tau))] if tau <= Yh/2 else [])
    return min(v) >= 0
TG = [i/100 for i in range(110, 401)]; LAM = [0, .25, .5, .75, 1]
def last_fail(c, c1, c2, lo=8, hi=800):
    last = None
    for n in range(lo, hi):
        if not any(c1(n, c, T) and c2(n, c, T, l) for T in TG for l in LAM): last = n
    return last
if __name__ == '__main__':
    for s in sys.argv[1:]:
        c = eval(s)
        print('c=%s last failing n: S23 %s | C1J+C2old %s | C1C+C2old %s | C1C+C2P %s' % (s,
              last_fail(c, C1old, C2old, 100), last_fail(c, C1J, C2old, 30), last_fail(c, C1C, C2old), last_fail(c, C1C, C2P)), flush=True)
