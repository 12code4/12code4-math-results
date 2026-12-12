# Checker B for row D2n5J (note.md), written independently of checker A (d2n5j_A.py / ia.py):
#  - mpmath interval arithmetic (iv, 40 digits; roots as exp(log(x)/k)), not Fractions;
#  - Case 1 is evaluated from the UNEXPANDED bound of Lemma J (note 3.3),
#        k * Sigma d^2 / Lambda*^2  <  k * Phi(xi),   xi = x/k,
#        Phi(xi) = xi + (nu(1 - d xi) + xi)(nu(1 - d xi) + 2 xi)
#                  + [A(1 - d xi)(A(1 - d xi) + (2 ym - tau) xi) + (4/5) n ym xi^2] / (2n),
#    and its sup over the box 0 <= x <= 1/T, klo <= k <= kmax is certified by adaptive bisection of the box
#    (no use of the convexity-in-k / quadratic-in-x argument of note 3.4);
#  - Case 2 (hybrid C2h, S23) re-implemented from the Theorem 10 note's displayed condition.
# usage: d2n5j_B.py pass c n T lam     certify C1J and C2h at (n, T, lam)
#        d2n5j_B.py fail c n           certify that every grid point fails at n (T 1.20..4.00 step 0.01, 5 lam)
#        d2n5j_B.py tail c N1 T lam    certify the tail inequality (note section 5) and C2h(N1)
#        d2n5j_B.py mono c n           diagnostic: f(x, k; M) <= f(x, k; M0) at sample points, M = t M0
import sys
from mpmath import iv, mpf
iv.dps = 40
def R(p, q=1): return iv.mpf(p) / q
def root(x, k): return iv.exp(iv.log(x) / k)
def lo(a): return a.a if hasattr(a, 'a') else a
def hi(a): return a.b if hasattr(a, 'b') else a
def vmin(a, b): return iv.mpf([min(a.a, b.a), min(a.b, b.b)])
def vmax(a, b): return iv.mpf([max(a.a, b.a), max(a.b, b.b)])
def setup(n, c):
    n = R(n); M0 = c * n * n; kmax = n + 3
    sig = iv.sqrt(M0 / kmax); X = 1 / root(M0, 3)
    eta = vmin(1 / sig, X / (1 - X))
    om = vmin(root((1 + 1 / sig) / M0, 3), 1 / (root(M0, 3) - 1))
    A = 1 + eta; nu = vmin(om, A * X)
    tau = M0 / (2 * n); ym = 2 * M0 / (2 * n - 1); d = ym - 2
    klo = vmax(R(8, 5) * M0 / (2 * n - 1) - 2, M0 / (2 * n - 1))
    return dict(n=n, M0=M0, kmax=kmax, eta=eta, A=A, nu=nu, tau=tau, ym=ym, d=d, klo=klo)
def f_box(P, x, k):
    xi = x / k; n, A, nu, d, ym, tau = P['n'], P['A'], P['nu'], P['d'], P['ym'], P['tau']
    u = 1 - d * xi
    Phi = xi + (nu * u + xi) * (nu * u + 2 * xi) + (A * u * (A * u + (2 * ym - tau) * xi) + R(4, 5) * n * ym * xi * xi) / (2 * n)
    return k * Phi
def c1j_sup_lt1(P, T, maxboxes=400000):
    # adaptive bisection of the box [0, 1/T] x [klo, kmax] (outer-rounded ends): True if every sub-box has an
    # interval enclosure of f below 1; None if the box budget runs out (never a claimed failure)
    X1 = (1 / R(T)).b; klo = P['klo'].a; kmax = P['kmax'].b
    stack = [(mpf(0), X1, klo, kmax)]; nb = 0
    while stack:
        xa, xb, ka, kb = stack.pop(); nb += 1
        if nb > maxboxes: return None
        if f_box(P, iv.mpf([xa, xb]), iv.mpf([ka, kb])).b < 1: continue
        if (xb - xa) / X1 > (kb - ka) / (kmax - klo): xm = (xa + xb) / 2; stack += [(xa, xm, ka, kb), (xm, xb, ka, kb)]
        else: km = (ka + kb) / 2; stack += [(xa, xb, ka, km), (xa, xb, km, kb)]
    return True, nb
def c1j_point_fail(P, T):
    # certified: some admissible point (x, k) has f >= 1  (so sup >= 1 and C1J fails)
    X1 = (1 / R(T)).a; kmx = P['kmax'].a; klo = P['klo'].b
    for k in (kmx, klo):
        for j in range(0, 41):
            x = X1 * j / 40
            if j == 40: x = X1
            if f_box(P, iv.mpf(x), iv.mpf(k)).a >= 1: return True
    return False
def C2h(n, c, T, lam):
    # Theorem 10 note 4.2 (D2n): q = 2, (delta_min, u, e) = (1/3, 4, 3); real form M = c n^2
    n = R(n); M = c * n * n; kmax = n + 3; T = R(T); lam = R(lam)
    sig = iv.sqrt(M / kmax); X = 1 / root(M, 3); eta = vmin(1 / sig, X / (1 - X))
    Lmin = 2 * (M / (2 * n - 1) - 1)
    Yh = (T * kmax - Lmin) * (1 + eta)
    dl = lam + (1 - lam) / 3; rho = lam / dl; U = lam + (1 - lam) * 4; E = 3 * lam + 4 * (1 - lam); b = E - U / 2
    tau = M / (2 * n)
    Zs = [(T * kmax - y + 2) * (1 + eta) + 2 * rho * y for y in (M / n, R(5, 4) * (kmax + 2))]
    Zh = vmax(Zs[0], Zs[1])
    # Psi(Z) = tau (Z - tau) if Z >= 2 tau else Z^2/4, nondecreasing in Z and tau
    def psi(z, t): return t * (z - t) if z >= 2 * t else z * z / 4
    th = iv.mpf([psi(Zh.a, tau.a), psi(Zh.b, tau.b)]) / (2 * M)
    kap = dl * (1 - th)
    m6 = root(M, 6)
    lhs = vmax(E * iv.sqrt(Yh), U / 2 * Yh / m6 + b * m6)
    rhs = kap * iv.sqrt(M)
    if kap.a > 0 and lhs.b <= rhs.a: return True
    if kap.b <= 0 or lhs.a > rhs.b: return False
    return None
def tail_lt1(c, N1, T):
    P = setup(N1, c); N = R(N1); A = P['A']; nu = P['nu']
    psi1 = 2 * c * N / (2 * N - 1)
    alpha = N * nu * nu + A * A / 2
    beta = 1 + 3 * nu + 2 * A * A / N - c / 4
    Gam = psi1 * psi1 * N * nu * nu + 2 / N + (c - 2 / N) * c * (A - R(3, 2)) / 2 + R(2, 5) * psi1
    klo, kmx = R(4, 5) * c - 2 / N, 1 + 3 / N
    X1 = 1 / R(T)
    # sup over kappa in [klo, kmx], x in [0, 1/T] of kappa alpha + beta x + Gam x^2/kappa, by box bisection
    stack = [(mpf(0), X1.b, klo.a, kmx.b)]; nb = 0
    while stack:
        xa, xb, ka, kb = stack.pop(); nb += 1
        if nb > 100000: return None
        kk = iv.mpf([ka, kb]); xx = iv.mpf([xa, xb])
        v = kk * alpha + beta * xx + Gam * xx * xx / kk
        if v.b < 1: continue
        if (xb - xa) * 3 > (kb - ka): xm = (xa + xb) / 2; stack += [(xa, xm, ka, kb), (xm, xb, ka, kb)]
        else: km = (ka + kb) / 2; stack += [(xa, xb, ka, km), (xa, xb, km, kb)]
    return True
LAMS = [0, 0.25, 0.5, 0.75, 1]
if __name__ == '__main__':
    mode = sys.argv[1]; num, den = sys.argv[2].split('/'); c = R(int(num), int(den))
    if mode == 'pass':
        n = int(sys.argv[3]); T = sys.argv[4]; lam = sys.argv[5]
        Tq = R(int(T.split('/')[0]), int(T.split('/')[1])) if '/' in T else R(T)
        lq = R(int(lam.split('/')[0]), int(lam.split('/')[1])) if '/' in lam else R(lam)
        P = setup(n, c)
        print('B pass c=%s n=%d T=%s lam=%s: C1J(box bisection)=%s C2h=%s' % (sys.argv[2], n, T, lam, c1j_sup_lt1(P, Tq), C2h(n, c, Tq, lq)), flush=True)
    elif mode == 'fail':
        n = int(sys.argv[3]); P = setup(n, c); bad = []
        for i in range(120, 401):
            T = R(i, 100)
            if c1j_point_fail(P, T): continue
            for lam in LAMS:
                if C2h(n, c, T, R(lam)) is not False: bad.append((i, lam))
        print('B fail c=%s n=%d: grid points not certified FALSE: %s' % (sys.argv[2], n, bad if bad else 'none'), flush=True)
    elif mode == 'tail':
        N1 = int(sys.argv[3]); T = sys.argv[4]; Tq = R(int(T.split('/')[0]), int(T.split('/')[1])); lam = sys.argv[5]
        lq = R(int(lam.split('/')[0]), int(lam.split('/')[1])) if '/' in lam else R(lam)
        print('B tail c=%s N1=%d T=%s lam=%s: tail inequality=%s C2h(N1)=%s' % (sys.argv[2], N1, T, lam, tail_lt1(c, N1, Tq), C2h(N1, c, Tq, lq)), flush=True)
    elif mode == 'mono':
        # diagnostic only: with A, nu frozen at M0, the unexpanded bound at M = t M0 versus at M0
        n = int(sys.argv[3]); P0 = setup(n, c); worst = -1e9; cnt = 0
        for t in (1, 1.01, 1.1, 1.3, 1.6, 2, 3):
            P = dict(P0); M = P0['M0'] * R(t); nn = P0['n']
            P['tau'] = M / (2 * nn); P['ym'] = 2 * M / (2 * nn - 1); P['d'] = P['ym'] - 2
            for j in range(1, 21):
                for k in (P0['klo'], (P0['klo'] + P0['kmax']) / 2, P0['kmax']):
                    x = R(j, 40)
                    if (P['d'] * x / k).b >= 1: continue
                    dv = f_box(P, x, k) - f_box(P0, x, k); worst = max(worst, float(dv.b)); cnt += 1
        print('B mono c=%s n=%d: %d sample points, max of f(M) - f(M0) (upper end) = %.3e  (<= 0 expected)' % (sys.argv[2], n, cnt, worst))
