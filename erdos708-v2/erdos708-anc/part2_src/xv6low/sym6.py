import sympy as sp
A, B, y, t, M, n, xi, d, ym, tau, m0, p, s, Mv = sp.symbols('A B y t M n xi d ym tau m0 p s Mv', positive=True)
# h_t(y) = F_t(Y=A(B-y), Z=Y+2y) gcd+unit parts
Y = A*(B-y)
F = Y**2/t**2 + Y/t + Y*t*(Y+2*y-t)/M
dF = sp.diff(F, y)
target = -2*A**2*(B-y)/t**2 - A/t + (t/M)*(-2*A*(A-1)*(B-y) - A*(2*y-t))
print('dF/dy matches:', sp.simplify(dF - target) == 0)
# normalised Phi_t(xi) with D = B - ym = Lambda* - d, xi = 1/Lambda*, w = 1 - d xi ; B = 1/xi + 1, ym = d+1
w = 1 - d*xi
Phi = xi + (A*w)**2/t**2 + A*w*xi/t + A*w*t*(A*w + (2*ym - t)*xi)/M
P0 = A**2/t**2 + A**2*t/M
P1 = 1 - 2*d*A**2/t**2 + A/t + A*t*(2*ym - t - 2*d*A)/M
P2 = A**2*d**2/t**2 - A*d/t + A*d*t*(A*d - 2*ym + t)/M
print('expansion matches:', sp.expand(Phi - (P0 + P1*xi + P2*xi**2)) == 0)
# check Phi equals g_t(ym)*xi^2 + xi with Lambda* = 1/xi
Ls = 1/xi; Bv = Ls + 1
g = F.subs({B: Bv, y: ym})
print('Phi = xi + g(ym)/Lambda*^2:', sp.simplify((xi + g*xi**2).subs(ym, d+1) - Phi.subs(ym, d+1)) == 0)
# M-derivative, t = tau = M/(2n), ym = M p, d = M p - 1
Phit = Phi.subs({t: M/(2*n)}).subs({ym: M*p, d: M*p-1})
dPt = sp.diff(Phit, M)
W = 1 - (M*p-1)*xi
claim = -2*A**2*W*p*xi/(M/(2*n))**2 + 2*A**2*W**2*(-1)*(2*n)**2/M**3*0  # placeholder
# just test sign numerically on random samples
import random
f = sp.lambdify((A, M, n, p, xi), dPt)
Phim = Phi.subs({t: m0}).subs({ym: M*p, d: M*p-1})
fm = sp.lambdify((A, M, n, p, xi, m0), sp.diff(Phim, M))
bad = 0; badm = 0; N = 0
for _ in range(200000):
    nn = random.uniform(10, 3000); c = random.uniform(0.3, 4); MM = c*nn*nn; pp = 1/(2*nn-1)
    AA = random.uniform(1, 1.5)
    dd = MM*pp - 1
    xx = random.uniform(0, 1/dd)      # w >= 0
    # also respect Lambda* >= T k > 2 ym (Case 1): xi <= 1/(2 ym)
    xx = min(xx, 1/(2*MM*pp))
    mm0 = random.uniform(0.5, 1)*MM**(1/3)
    N += 1
    if f(AA, MM, nn, pp, xx) > 1e-15: bad += 1
    if fm(AA, MM, nn, pp, xx, mm0) > 1e-15: badm += 1
print('dPhi_tau/dM > 0 samples:', bad, ' dPhi_m0/dM > 0 samples:', badm, 'of', N)
# Case 2: G(u) concavity: G'' = dl*(-3 Z u + 10 u^3/ ... )
u, Z, Yh, U, b, dl = sp.symbols('u Z Yh U b dl', positive=True)
G = dl*(sp.sqrt(M)*u - Z*u**3/(2*sp.sqrt(M)) + u**5/(2*sp.sqrt(M))) - U/2*Yh - b*u**2
print('G\'\' =', sp.simplify(sp.diff(G, u, 2)))
yy = sp.symbols('yy', positive=True)
phi = sp.sqrt(M/yy)*(1 - yy*(Z-yy)/(2*M))
print('phi\'\' =', sp.simplify(sp.diff(phi, yy, 2)))
print('y*phi(y) - [G + U/2 Yh + b u^2]/dl at y=u^2:', sp.simplify((yy*phi).subs(yy, u**2) - (sp.sqrt(M)*u - Z*u**3/(2*sp.sqrt(M)) + u**5/(2*sp.sqrt(M)))))
