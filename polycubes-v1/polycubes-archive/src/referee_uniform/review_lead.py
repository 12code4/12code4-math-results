"""review_lead.py -- Part 4 (NOT blind): tests of the lead's src/uniform.py against the referee code.

Written only after notes/referee-uniform.md sections 1-8 were finished.  Imports ../uniform.py
read-only (no bytecode is written).  What it checks:
  T1  uniform.f_generic == refcore.f_ball at 400 random real/complex points (ball arithmetic).
  T2  uniform.f_series(12) == refcore.series_f(12) (exact).
  T3  uniform.circle: certifies targets 14.879 and 14.8786, refuses 14.87 and 14
      (true M3 = 14.87850058...; referee enclosure [14.878500587, 14.878967169]).
      With --slow also the target 14.8785 (must be refused; takes ~1 min, bisects to 2^-40).
  T4  the pieces circle() relies on: arb(0, rho) has radius >= rho; the length-2 acb_series
      derivative equals f' (compared with the 200-term Taylor series); a box enclosure of f'
      contains f' at sample points of the box.
  T5  uniform.exact_bound(d) == referee F_d/(Wq) for d = 2..30 (exact).
  T6  uniform.constraint(): the rational function E = num/den is rebuilt with python-flint
      rational-function arithmetic (exact identity num_sympy*den_flint == num_flint*den_sympy);
      real roots of n1 and den isolated with flint's certified complex roots (none in [0,1/4]);
      semantics of sympy count_roots on closed intervals; direction of the reduction at samples.
  T7  Entry 3 section 1: c_2(a,b) = a^2/2 - 3a - 3b/2 + 65/6 and
      D = (a-1-b) s^2 + (3-2a-b-c3) s^3 + ... at 60 random rational (a, b, c3) (exact series).
Run:  python3 review_lead.py [--slow]        (~20 s)
"""
import sys
import os
import time
import random
import cmath
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from fractions import Fraction as Fr
import sympy as sp
from flint import arb, acb, acb_series, ctx, fmpq, fmpq_poly, fmpz_poly, fmpq_series
import uniform as U
import refcore as RC

Q = fmpq


def t1_t2_t5():
    ctx.prec = 200
    cst = lambda x: acb(arb(Q(x.numerator, x.denominator)))
    random.seed(1)
    worst = 0.0
    for _ in range(300):
        rad = random.choice([1 / 26, 0.01, 0.1, 0.19, 0.24])
        z = cmath.rect(rad * random.uniform(0.3, 1), random.uniform(-3.14159, 3.14159))
        zz = acb(z.real, z.imag)
        worst = max(worst, float((U.f_generic(zz, acb(1), cst) - RC.f_ball(zz)).abs_upper()))
    for _ in range(100):
        x = arb(random.uniform(0.001, 0.25))
        worst = max(worst, float((U.f_generic(acb(x), acb(1), cst) - acb(RC.f_ball(x))).abs_upper()))
    print('T1  max |f_generic - f_ball| over 400 points: %.2e' % worst)
    assert worst < 1e-40
    cs, mine = U.f_series(12), RC.series_f(12)
    ok = all(Q(c.numerator, c.denominator) == m for c, m in zip(cs, mine))
    print('T2  f_series(12) == referee series:', ok)
    assert ok
    ok = True
    for d in range(2, 31):
        s, W, q, c, F, G = RC.F_exact(d)
        lam = U.exact_bound(d)
        ok = ok and Q(lam.numerator, lam.denominator) == F / (W * q)
    print('T5  exact_bound(d) == referee F_d/(Wq), d = 2..30:', ok)
    assert ok


def t3(slow):
    for tgt, expect in [('14879/1000', True), ('148786/10000', True), ('1487/100', False), ('14', False)] + \
                       ([('148785/10000', False)] if slow else []):
        t0 = time.time()
        try:
            U.circle(13, Fr(tgt), verbose=False)
            got = True
        except RuntimeError:
            got = False
        print('T3  circle target %s: %s (expected %s)  %.1f s'
              % (tgt, 'certified' if got else 'refused', 'certified' if expect else 'refused', time.time() - t0))
        assert got == expect


def t4():
    ctx.prec = 160
    ctx.cap = 2
    rho = (arb(1) / 26 * arb.pi() / 7).upper()
    b = arb(0, rho)
    assert bool(b.rad() >= rho) and b.contains(rho) and b.contains(-rho)
    cst_ball = lambda x: acb(arb(x.numerator) / x.denominator)
    cst_ser = lambda x: acb_series([cst_ball(x)])
    co = RC.series_f(200)
    ctx.cap = 2

    def fprime_taylor(z):
        v = acb(0)
        for k in range(len(co) - 1, 0, -1):
            v = v * z + k * arb(co[k])
        return v
    worst = 0.0
    for j in range(40):
        zc = cmath.rect(1 / 26, 3.14159 * j / 40)
        z = acb(zc.real, zc.imag)
        fs = U.f_generic(acb_series([z, acb(1)]), acb_series([acb(1)]), cst_ser)
        worst = max(worst, float((fs[1] - fprime_taylor(z)).abs_upper()))
    zc = cmath.rect(1 / 26, 1.17)
    z0 = acb(zc.real, zc.imag)
    box = z0 + acb(arb(0, 1e-3), arb(0, 1e-3))
    fsb = U.f_generic(acb_series([box, acb(1)]), acb_series([acb(1)]), cst_ser)[1]
    inside = all(fsb.contains(fprime_taylor(z0 + acb(dx, dy)))
                 for dx in (-1e-3, 0, 1e-3) for dy in (-1e-3, 0, 1e-3))
    print("T4  arb(0,rho) radius ok; max |series f' - Taylor f'| at 40 points: %.2e; box enclosure contains f': %s"
          % (worst, inside))
    print("    (box half-width 1e-3 at arg 1.17: enclosure radius of f' is %.1f, true |g'| there is about 0.06)"
          % float(fsb.real.rad()))
    assert worst < 1e-30 and inside


class RF:
    """rational function over Q (reduced)"""
    def __init__(self, n, d=None):
        n = n if isinstance(n, fmpq_poly) else fmpq_poly(n)
        d = fmpq_poly([1]) if d is None else (d if isinstance(d, fmpq_poly) else fmpq_poly(d))
        g = n.gcd(d)
        if g.degree() > 0:
            n, d = n // g, d // g
        self.n, self.d = n, d

    def _c(self, o): return o if isinstance(o, RF) else RF([o])
    def __add__(self, o): o = self._c(o); return RF(self.n * o.d + o.n * self.d, self.d * o.d)
    def __sub__(self, o): o = self._c(o); return RF(self.n * o.d - o.n * self.d, self.d * o.d)
    def __mul__(self, o): o = self._c(o); return RF(self.n * o.n, self.d * o.d)
    def __truediv__(self, o): o = self._c(o); return RF(self.n * o.d, self.d * o.n)


def t6():
    ctx.prec = 200
    out = U.constraint()
    print('T6  uniform.constraint():', out)
    # the lead's E, rebuilt with sympy exactly as in constraint()
    s = sp.symbols('s')
    W = s + sp.Rational(9, 2) * s ** 2
    t = s + sp.Rational(7, 2) * s ** 2 - 10 * s ** 3
    q = 1 + t
    rho = sp.cancel(W / t - 1)
    mu = q * W / (1 + q * W) + (1 / (2 * s) - 1) * 2 * W * (1 + q * W) / (1 + 2 * W + q * W ** 2)
    E = sp.together(sp.cancel((rho - rho ** 2 / 2 + rho ** 3 / 3 - rho ** 4 / 4) - mu * (t - t ** 2 / 2 + t ** 3 / 3)))
    num, den = sp.fraction(E)
    num = sp.Poly(sp.expand(num), s)
    den = sp.Poly(sp.expand(den), s)
    # independent: flint
    Wf = RF([0, 1, Q(9, 2)]); tf = RF([0, 1, Q(7, 2), -10]); qf = RF([1, 1, Q(7, 2), -10])
    rf = Wf / tf - 1
    mf = RF([1], [0, 2]) - 1
    Af = qf * Wf + 1
    Pf = Wf * 2 + qf * Wf * Wf + 1
    muf = qf * Wf / Af + mf * (Wf * 2) * Af / Pf
    Ef = (rf - rf * rf / 2 + rf * rf * rf / 3 - rf * rf * rf * rf / 4) - muf * (tf - tf * tf / 2 + tf * tf * tf / 3)
    to_f = lambda p: fmpq_poly([Q(int(sp.Rational(x).p), int(sp.Rational(x).q)) for x in p.all_coeffs()[::-1]])
    same = to_f(num) * Ef.d == Ef.n * to_f(den)
    print('    sympy num/den == flint num/den (cross-multiplied, exact):', same,
          '; degrees %d/%d; den(0) = %s' % (num.degree(), den.degree(), den.eval(0)))
    assert same

    def zprim(p):
        p = p * p.denom()
        return fmpz_poly([int(c) for c in p.coeffs()])
    k = next(i for i, c in enumerate(Ef.n.coeffs()) if c != 0)
    n1 = fmpq_poly(Ef.n.coeffs()[k:])

    def real_roots(zp):
        res = []
        for fac, mult in zp.factor()[1]:
            for r, _ in fac.complex_roots():
                if r.imag.contains(0):
                    res.append(r.real)
        return res
    quarter = arb(1) / 4
    rn, rd = real_roots(zprim(n1)), real_roots(zprim(Ef.d))
    none_n = all(bool(r < 0) or bool(r > quarter) for r in rn)
    none_d = all(bool(r < 0) or bool(r > quarter) for r in rd)
    print('    order k = %d, n1 degree %d, n1(0)/den(0) = %s' % (k, n1.degree(), n1(Q(0)) / Ef.d(Q(0))))
    print('    real roots of n1:', sorted(round(float(r.mid()), 4) for r in rn), ' none in [0,1/4]:', none_n)
    print('    real roots of den:', sorted(round(float(r.mid()), 4) for r in rd), ' none in [0,1/4]:', none_d)
    print('    den factor degrees (with multiplicity):', [(f.degree(), m) for f, m in zprim(Ef.d).factor()[1]])
    assert none_n and none_d and k == 2
    x = sp.symbols('x')
    sem = (sp.Poly(x * (x - 1), x).count_roots(0, 1), sp.Poly((x - 1) ** 2, x).count_roots(0, 1),
           sp.Poly(x ** 2, x).count_roots(0, 1))
    print('    sympy count_roots on [0,1] for x(x-1), (x-1)^2, x^2:', sem, '(closed interval, distinct roots)')
    assert sem == (2, 1, 1)
    import mpmath as mp
    mp.mp.dps = 30
    ok = True
    for n_, d_ in [(1, 1000), (1, 100), (1, 26), (1, 10), (1, 5), (1, 4)]:
        sv = mp.mpf(n_) / d_
        Wv = sv + 4.5 * sv * sv; qv = 1 + sv + 3.5 * sv * sv - 10 * sv ** 3; mv = 1 / (2 * sv) - 1
        muv = qv * Wv / (1 + qv * Wv) + mv * 2 * Wv * (1 + qv * Wv) / (1 + 2 * Wv + qv * Wv * Wv)
        true = mp.log(Wv / (qv - 1)) - muv * mp.log(qv)
        tt = qv - 1; rh = Wv / tt - 1
        Ev = rh - rh ** 2 / 2 + rh ** 3 / 3 - rh ** 4 / 4 - muv * (tt - tt ** 2 / 2 + tt ** 3 / 3)
        ok = ok and (true >= Ev > 0)
    print('    floats: ln(W/(q-1)) - mu ln q >= E > 0 at s = 1/1000, 1/100, 1/26, 1/10, 1/5, 1/4:', ok)
    assert ok


def t7():
    def coeffs(a_, b_, c3_, cap=9):
        ctx.cap = cap
        s = fmpq_series([0, 1]); one = fmpq_series([1])
        u = one + a_ * s; W = s * u
        q = one + s + b_ * s * s + c3_ * s * s * s
        A = one + q * W; P = one + 2 * W + q * W * W; Pinv = P.inv()
        a = q * W * A.inv(); b = 2 * W * A * Pinv; c = q * W * W * Pinv
        beta = (one - 2 * s) * u * A * Pinv; gamma = (one - 2 * s) * q * s * u * u * Pinv * Q(1, 2)
        L = q.log()
        D = W * (-((a + beta) * L)).exp() - (q - 1)
        mlogP = (one - 2 * s) * fmpq_series(P.log().coeffs()[1:]) * Q(1, 2)
        E = (mlogP - 1).exp()
        E2 = gamma + (beta * beta - beta * b) * Q(1, 2)
        E3 = (beta - b) * gamma + beta * (beta - b) * (beta - 2 * b) * Q(1, 6)
        E4 = (gamma * (gamma - c) * Q(1, 2) + gamma * (beta - b) * (beta - 2 * b) * Q(1, 2)
              + beta * (beta - b) * (beta - 2 * b) * (beta - 3 * b) * Q(1, 24))
        R2 = 2 * (E2 + a * beta); R3 = 6 * (E3 + a * E2); R4 = 24 * (E4 + a * E3)
        corr = one - L * R2 * Q(1, 2) + L * L * (R4 + 4 * R3 + 2 * R2) * Q(1, 8)
        f = A * E * corr * (u * q).inv()
        return f.coeffs(), list(D.coeffs()) + [Q(0)] * 6
    random.seed(7)
    ok = True
    for _ in range(60):
        a_, b_, c3_ = (Q(random.randint(-40, 40), random.randint(1, 9)) for _ in range(3))
        fc, Dc = coeffs(a_, b_, c3_)
        ok = ok and fc[0] == 1 and fc[1] == -3 and fc[2] == a_ * a_ / 2 - 3 * a_ - Q(3, 2) * b_ + Q(65, 6)
        ok = ok and Dc[0] == 0 and Dc[1] == 0 and Dc[2] == a_ - 1 - b_ and Dc[3] == 3 - 2 * a_ - b_ - c3_
    e1 = coeffs(Q(0), Q(-2), Q(0))[0][:4]
    print('T7  Entry 3 sec. 1 formulas at 60 random rational (a,b,c3):', ok,
          '; Entry 1 parameters (0,-2,0): f =', ', '.join(str(x) for x in e1))
    assert ok


if __name__ == '__main__':
    t1_t2_t5()
    t3('--slow' in sys.argv)
    t4()
    t6()
    t7()
    print('review_lead: all tests passed')
