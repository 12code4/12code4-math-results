# lower060: float sensitivity of row D3Lv's n0 (not a certificate).  Knobs (env): CAPF (scale cap), VVT (tau-branch V-V
# coefficient), CVF (scale m0-branch V-V), P (pieces), PERPIECE (1: lambda chosen per piece), EF (scale E), KLO (scale klo).
import sys, math, os
from fractions import Fraction as F
CAPF = float(os.environ.get('CAPF', 1)); VVT = float(os.environ.get('VVT', 20/31)); CVF = float(os.environ.get('CVF', 1))
P = int(os.environ.get('P', 16)); PERPIECE = int(os.environ.get('PERPIECE', 0)); EF = float(os.environ.get('EF', 1))
TG = [x/100 for x in range(150, 451)]; LAMS = [l/8 for l in range(9)]
def ok(c, n):
    q_, dmin, uu, ee, kex = 3, 4/15, 8, 7, 1
    ycap = 31/21*CAPF; cV = 20/21*CVF; kap = 5
    M = c*n*n; kmax = n+kex; sig = math.sqrt(M/kmax); X = M**(-1/3)
    A = 1+min(1/sig, X/(1-X)); tau = M/(2*n); yo = M/(2*n-1); m0 = M**(1/3); ym = 3*yo; d = ym-3
    klo = max(8/3*yo-6, yo); sM = math.sqrt(M)
    if m0 > d: return False
    def qmax(a0, a1, a2, X):
        v = [a0, a0+a1*X+a2*X*X]
        if a2 < 0 and 0 < -a1/(2*a2) < X: v.append(a0-a1*a1/(4*a2))
        return max(v)
    def c1(T):
        X = 1/T; w = 0
        for t, tM, extra in ((tau, 1/(2*n), VVT*ym), (m0, m0/M, 0)):
            P0 = A*A/t**2+A*A*tM; P1 = 1-2*d*A*A/t**2+(2*q_-1)*A/t+A*tM*(2*ym-t-2*d*A)
            P2 = A*A*d*d/t**2-(2*q_-1)*A*d/t+q_*(q_-1)+A*d*tM*(A*d-2*ym+t)+extra
            for k in (klo, kmax):
                a2 = P2/k+((cV*(1+kap/k)) if t == m0 else 0)
                w = max(w, qmax(k*P0, P1, a2, X))
        return w < 1
    def Ps(Z): return Z*Z/4-max(0, Z/2-tau)**2
    def piece_ok(T, lam, ya, yb):
        dl = lam+(1-lam)*dmin; rho = lam/dl; E = (4*lam+8*(1-lam))*EF; U = lam+8*(1-lam); b = E-U/2
        Yb = lambda y: A*(T*kmax+q_-y); Zb = lambda y: Yb(y)+2*rho*y
        G = lambda u, Y, Z: dl*(sM*u-Z*u**3/(2*sM)+u**5/(2*sM))-U/2*Y-b*u*u
        Ya = Yb(ya)
        if Ya <= m0: return True
        if Ps(max(Zb(ya), Zb(yb)))/(2*M) >= 1: return False
        yh = min(tau, Ya)
        if dl*math.sqrt(M/yh)*(1-rho*yh*yb/M) < E: return False
        uh2 = min(tau, Ya/2)
        if uh2 >= m0:
            ul, uh = math.sqrt(m0), math.sqrt(uh2)
            for i in range(41):
                u = ul+(uh-ul)*i/40
                if G(u, Yb(ya), Zb(ya)) < 0 or G(u, Yb(yb), Zb(yb)) < 0: return False
        if Ya/2 >= tau:
            for y in (ya, yb):
                if dl*(1-Ps(Zb(y))/(2*M))*sM*math.sqrt(tau)-U/2*Yb(y)-b*tau < 0: return False
        return True
    def c2(T, lam):
        ymax = min(ycap*(kmax+kap), T*kmax+q_)
        for j in range(P):
            ya = ym+(ymax-ym)*j/P; yb = ym+(ymax-ym)*(j+1)/P
            if PERPIECE:
                if not any(piece_ok(T, l, ya, yb) for l in LAMS): return False
            elif not piece_ok(T, lam, ya, yb): return False
        return True
    for T in TG:
        if not c1(T): continue
        for lam in (LAMS if not PERPIECE else [0]):
            if c2(T, lam): return True
    return False
def n0(c, lo=150, hi=900):
    # last failing n by scan downward from hi (no monotonicity assumed beyond a coarse scan)
    last = None
    for n in range(lo, hi):
        if not ok(c, n): last = n
    return (last + 1) if last else lo
if __name__ == '__main__':
    for s in sys.argv[1:]:
        c = float(F(s)); print('c=%s n0(float)=%d' % (s, n0(c, 300, 700)), flush=True)
