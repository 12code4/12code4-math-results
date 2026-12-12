# lower060: float diagnostic for row D3Lv (S30 D3L with VV*, S33) -- which sub-condition binds, by how much.
# Not a certificate.  Mirrors d3l_A's conditions (C1Q, C2J with P pieces) in floats with explicit margins.
# usage: diag_d3lv.py c n [P]
import sys, math
from fractions import Fraction as F
c = float(F(sys.argv[1])); n = int(sys.argv[2]); P = int(sys.argv[3]) if len(sys.argv) > 3 else 16
q_, dmin, uu, ee, kex = 3, 4/15, 8, 7, 1
c3 = 20/31; ycap = 31/21; cV = 20/21; kap = 5
M = c*n*n; kmax = n+kex; sig = math.sqrt(M/kmax); X = M**(-1/3)
A = 1+min(1/sig, X/(1-X)); tau = M/(2*n); yo = M/(2*n-1); m0 = M**(1/3); ym = 3*yo; d = ym-3
klo = max(8/3*yo-6, yo); sM = math.sqrt(M)
def qmax(a0, a1, a2, X):
    v = [a0, a0+a1*X+a2*X*X]
    if a2 < 0 and 0 < -a1/(2*a2) < X: v.append(a0-a1*a1/(4*a2))
    return max(v)
def c1(T):
    X = 1/T; res = {}
    for nm, t, tM, extra in (('tau', tau, 1/(2*n), c3*ym), ('m0', m0, m0/M, 0)):
        P0 = A*A/t**2+A*A*tM; P1 = 1-2*d*A*A/t**2+(2*q_-1)*A/t+A*tM*(2*ym-t-2*d*A)
        P2 = A*A*d*d/t**2-(2*q_-1)*A*d/t+q_*(q_-1)+A*d*tM*(A*d-2*ym+t)+extra
        for kn, k in (('klo', klo), ('kmax', kmax)):
            a2 = P2/k+((cV*(1+kap/k)) if nm == 'm0' else 0)
            res[(nm, kn)] = qmax(k*P0, P1, a2, X)
    return res
def Ps(Z): return Z*Z/4-max(0, Z/2-tau)**2
def c2(T, lam, P=P):
    dl = lam+(1-lam)*dmin; rho = lam/dl; E = 4*lam+8*(1-lam); U = lam+8*(1-lam); b = E-U/2
    ymax = min(ycap*(kmax+kap), T*kmax+q_)
    Yb = lambda y: A*(T*kmax+q_-y); Zb = lambda y: Yb(y)+2*rho*y
    G = lambda u, Y, Z: dl*(sM*u-Z*u**3/(2*sM)+u**5/(2*sM))-U/2*Y-b*u*u
    worst = (1e9, None)
    for j in range(P):
        ya = ym+(ymax-ym)*j/P; yb = ym+(ymax-ym)*(j+1)/P; Ya = Yb(ya)
        if Ya <= m0: continue
        th = Ps(max(Zb(ya), Zb(yb)))/(2*M)
        if 1-th < worst[0]: worst = min(worst, (1-th, ('theta', j)))
        yh = min(tau, Ya); v = dl*math.sqrt(M/yh)*(1-rho*yh*yb/M)
        worst = min(worst, ((v-E)/E, ('r1', j)))
        uh2 = min(tau, Ya/2)
        if uh2 >= m0:
            ul, uh = math.sqrt(m0), math.sqrt(uh2)
            for y in (ya, yb):
                for i in range(201):
                    u = ul+(uh-ul)*i/200; g = G(u, Yb(y), Zb(y))
                    rel = g/(dl*sM*u)
                    worst = min(worst, (rel, ('G', j, 'ya' if y == ya else 'yb', round(u, 2), round(Ya/tau, 2))))
        if Ya/2 >= tau:
            for y in (ya, yb):
                gt = dl*(1-Ps(Zb(y))/(2*M))*sM*math.sqrt(tau)-U/2*Yb(y)-b*tau
                worst = min(worst, (gt/(dl*sM*math.sqrt(tau)), ('v', j)))
    return worst
print('c=%g n=%d M=%.0f tau=%.2f m0=%.2f ym=%.1f klo=%.1f kmax=%d A=%.5f ymax(cap)=%.1f' % (c, n, M, tau, m0, ym, klo, kmax, A, ycap*(kmax+kap)))
for T in [x/100 for x in range(150, 451, 5)]:
    r = c1(T); w = max(r.values()); kk = max(r, key=r.get)
    best = max(((c2(T, l/8), l/8) for l in range(9)), key=lambda z: z[0][0])
    print('T=%.2f  C1 worst %.4f at %s | C2 best lam=%.3f worst rel margin %.4f at %s' % (T, w, kk, best[1], best[0][0], best[0][1]))
