# Referee 2 (lower060 note, sections 3-4): symbolic checks with sympy, written from the note (not from d3y.py / x6c.py).
#  D1  C1Y-sigma normalisation: xi + xi^2 (F_tau(Ybar, Ybar + 2y) + Rh*y) == Phi_tau(xi; y), Ybar = A (1/xi + 3 - y).
#  D2  d3y.coefA's expanded coefficients a0 + a1 x + a2 x^2 == k Phi_tau(x/k; y).
#  D3  k -> k Phi_tau(x/k; y) has the form k Phi0 + Phi1 x + Phi2 x^2 / k with Phi0 = A^2/tau^2 + A^2 tau/M.
#  D4  dPhi_tau/dM at fixed (xi, y, A, Rh), tau = M/(2n):  equals a sum of terms each <= 0 when w >= 0, xi >= 0.
#  D5  m0-branch: d3y.m0_branch_A's P0, P1, P2 + c_V (1 + kappa/k) == expansion of k Phi_m0(x/k; k) (C1Q).
#  X1  chord of q(y) = y^2 (Y - y) through (m0, q(m0)), (tau, q(tau)): lam, I as in x6c checker B; H(Y/t) == F0_t(Y).
#  X2  the quadratic in s = 1/t:  r(r-1) + (r I + lam Y)/M at r = Y s has s^2 coefficient Y^2 (convex).
#  X3  k Sum d^2 / Lambda^2 bound at Y = A Lambda: x + k F0_t(A Lambda)/Lambda^2 == k(A^2/t^2 + A^2 t/M) + x (1 - A/t - A t^2/M).
#  X4  x6c checker B's fval(t) == k sv + k sv^2 F0_t(A/sv) for t in {tau, m0}.
#  X5  dF0_t/dY = 2Y/t^2 - 1/t + t(2Y - t)/M.
#  X6  t = tau: d/dtau [-(1/tau + tau/(2n))] = -(1/tau^2 - 1/(2n)) ... sign <= 0 iff tau^2 >= 2n;  t = M^(1/3):
#      value 2 n A^2 s^2 + (1 - 2 A s)/T with s = M^(-1/3).
#  X7  d/du [u^3/(u-1)^2] = u^2 (u-3)/(u-1)^3  (M/(M^(1/3)-1)^2 increasing for M^(1/3) > 3).
#  X8  (star) with E = U = 1, b = 1/2, delta = 1:  ybar * [phi(ybar) - (r+1)/2] == G(u; Y) at ybar = u^2, r = Y/u^2.
#  X9  Psi(Y) vs tau(Y - tau) for Y < 2 tau: Y^2/4 - tau (Y - tau) = (Y/2 - tau)^2 >= 0  (note's "Psi(Y) <= tau(Y - tau)"
#      is reversed on Y < 2 tau; the needed Psi(Y) < 2 tau^2 holds since Y^2/4 < tau^2 there).
import sympy as sp
out = []
def ok(name, expr):
    e = sp.simplify(sp.expand(expr))
    out.append('%-4s %s' % (name, 'OK (difference 0)' if e == 0 else 'MISMATCH: %s' % e))

xi, y, A, M, n, k, x, Rh, T, Y, t, Lam, s, u, m0, tau_s = sp.symbols('xi y A M n k x Rh T Y t Lambda s u m0 tau', positive=True)
tau = M / (2 * n)
w = 1 - (y - 3) * xi
PhiTau = xi + A**2 * w**2 / tau**2 + 5 * A * w * xi / tau + 6 * xi**2 + A * w * tau * (A * w + (2 * y - tau) * xi) / M + Rh * y * xi**2
# D1
Ybar = A * (1 / xi + 3 - y)
Ft = lambda Yv, Zv, tt, q: Yv**2 / tt**2 + (2 * q - 1) * Yv / tt + q * (q - 1) + Yv * tt * (Zv - tt) / M
ok('D1', xi + xi**2 * (Ft(Ybar, Ybar + 2 * y, tau, 3) + Rh * y) - PhiTau)
# D2: d3y.coefA
d = y - 3; P0 = A**2 / tau**2 + A**2 * tau / M
a0 = k * P0
a1 = 1 - 2 * d * P0 + 5 * A / tau + A * tau * (2 * y - tau) / M
a2 = (d**2 * P0 - 5 * A * d / tau + 6 - A * tau * d * (2 * y - tau) / M + Rh * y) / k
ok('D2', a0 + a1 * x + a2 * x**2 - k * PhiTau.subs(xi, x / k))
# D3
pol = sp.Poly(sp.expand(PhiTau), xi)
ok('D3', pol.coeff_monomial(1) - P0)
# D4: derivative in M at fixed (xi, y, A, Rh, n)
dM = sp.diff(PhiTau, M)
W = sp.Symbol('W', positive=True)  # W = w >= 0 (treated as an independent symbol)
PhiW = xi + A**2 * W**2 / tau**2 + 5 * A * W * xi / tau + 6 * xi**2 + A * W * tau * (A * W + (2 * y - tau) * xi) / M + Rh * y * xi**2
dMW = sp.expand(sp.diff(PhiW, M))
terms = sp.Add.make_args(dMW)
out.append('D4   dPhi_tau/dM (w as W >= 0) = ' + str(sp.factor(dMW)) + ';  terms: ' + ', '.join(str(sp.factor(tm)) for tm in terms))
out.append('D4   all terms are monomials with negative coefficient in positive symbols: %s'
           % all(tm.as_coeff_Mul()[0] < 0 for tm in terms))
# D5: m0-branch
ym, CVs, KAP = sp.symbols('y_m c_V kappa', positive=True)
dm = ym - 3; wm = 1 - dm * xi
PhiM0 = xi + A**2 * wm**2 / m0**2 + 5 * A * wm * xi / m0 + 6 * xi**2 + A * wm * m0 * (A * wm + (2 * ym - m0) * xi) / M + CVs * (k + KAP) * xi**2
Q0 = A**2 / m0**2 + A**2 * m0 / M
Q1 = 1 - 2 * dm * A**2 / m0**2 + 5 * A / m0 + A * (m0 / M) * (2 * ym - m0 - 2 * dm * A)
Q2 = A**2 * dm**2 / m0**2 - 5 * A * dm / m0 + 6 + A * dm * (m0 / M) * (A * dm - 2 * ym + m0)
ok('D5', k * Q0 + Q1 * x + (Q2 / k + CVs + CVs * KAP / k) * x**2 - k * PhiM0.subs(xi, x / k))

# X1: chord
tt = sp.Symbol('tau', positive=True)
q = lambda z: z**2 * (Y - z)
lam = Y * (tt + m0) - (tt**2 + tt * m0 + m0**2)
I0 = m0 * tt * (tt + m0 - Y)
ok('X1a', (I0 + lam * m0) - q(m0))
ok('X1b', (I0 + lam * tt) - q(tt))
F0 = lambda tv: Y**2 / tv**2 - Y / tv + Y * tv * (Y - tv) / M
H = lambda r: r * (r - 1) + (r * I0 + lam * Y) / M
ok('X1c', H(Y / tt) - F0(tt))
ok('X1d', H(Y / m0) - F0(m0))
# X2
Hs = sp.expand(H(Y * s))
out.append('X2   s^2 coefficient of H(Y s): %s' % sp.Poly(Hs, s).coeff_monomial(s**2))
# X3
kk = sp.Symbol('k', positive=True)
expr = kk / Lam + kk * F0(t).subs(Y, A * Lam) / Lam**2
ok('X3', expr - (kk * (A**2 / t**2 + A**2 * t / M) + (kk / Lam) * (1 - A / t - A * t**2 / M)))
# X4: checker B fval
sv = sp.Symbol('sv', positive=True)
for nm, tv in (('X4a', tt), ('X4b', m0)):
    fval = (kk * sv + kk * A**2 / tv**2 - kk * A * sv / tv + kk * A * m0 * tt * ((tt + m0) * sv - A) / (tv * M)
            + kk * A * (A * (tt + m0) - sv * (tt**2 + tt * m0 + m0**2)) / M)
    Yv = A / sv
    ok(nm, fval - (kk * sv + kk * sv**2 * H(Yv / tv).subs(Y, Yv)))
# X5
ok('X5', sp.diff(F0(t), Y) - (2 * Y / t**2 - 1 / t + t * (2 * Y - t) / M))
# X6
nn = sp.Symbol('n', positive=True)
hh = 1 / tt + tt / (2 * nn)
out.append('X6a  d/dtau (1/tau + tau/(2n)) = %s  (>= 0 iff tau^2 >= 2n)' % sp.simplify(sp.diff(hh, tt)))
Mv = sp.Symbol('M', positive=True)
tm = Mv**sp.Rational(1, 3)
val = nn * (A**2 / tm**2 + A**2 * tm / Mv) + (1 - A / tm - A * tm**2 / Mv) / T
ss = sp.Symbol('s', positive=True)
ok('X6b', sp.simplify(val.subs(Mv, ss**-3)) - (2 * nn * A**2 * ss**2 + (1 - 2 * A * ss) / T))
out.append('X6c  d/ds [2nA^2 s^2 + (1 - 2As)/T] = %s  (>= 0 iff s >= 1/(2nAT), i.e. M^(1/3) <= 2nAT)'
           % sp.diff(2 * nn * A**2 * ss**2 + (1 - 2 * A * ss) / T, ss))
# X7
uu = sp.Symbol('u', positive=True)
ok('X7', sp.diff(uu**3 / (uu - 1)**2, uu) - uu**2 * (uu - 3) / (uu - 1)**3)
# X8: (star) -> G
sM = sp.Symbol('sqrtM', positive=True)
Yh = sp.Symbol('Y', positive=True)
ybar = uu**2; r = Yh / ybar
phi = (sM / uu) * (1 - ybar * (Yh - ybar) / (2 * sM**2))
G = sM * uu - Yh * uu**3 / (2 * sM) + uu**5 / (2 * sM) - Yh / 2 - uu**2 / 2
ok('X8', ybar * (phi - ((r - 1) / 2 + 1)) - G)
out.append('X8b  dG/dY = %s (< 0)' % sp.diff(G, Yh))
# X9
out.append('X9   Y^2/4 - tau (Y - tau) = %s' % sp.factor(Y**2 / 4 - tt * (Y - tt)))
print('\n'.join(out))
