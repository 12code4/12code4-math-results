"""Independent evaluator of conditions (C1) and (C2) of the row D_q^{e_x} (supplement, Section r22),
written from the TEXT of rowsS22.tex / rowsG1.tex / rowsG2.tex only.  mpmath interval arithmetic.

Each condition returns 'T' (certified true), 'F' (certified false) or '?' (undecided).
Option b_half: if True, (C1) additionally requires b* >= 1/2 (the released text); if False, the proposed fix.
"""
from mpmath import iv, mpf
from fractions import Fraction as Fr
iv.dps = 60

def I(x):
    if isinstance(x, Fr):
        return iv.mpf(x.numerator) / iv.mpf(x.denominator)
    return iv.mpf(x)

def imin(a, b):
    return iv.mpf([min(a.a, b.a), min(a.b, b.b)])

def imax(a, b):
    return iv.mpf([max(a.a, b.a), max(a.b, b.b)])

def cbrt(x):
    # x > 0 interval
    return iv.exp(iv.log(x) / 3)

def sixth(x):
    return iv.exp(iv.log(x) / 6)

DELTA = {2: Fr(1, 3), 3: Fr(4, 15), 4: Fr(8, 35)}
PR = [2, 3, 5, 7]

def consts(q):
    d = Fr(1)
    for p in PR[:q]:
        d *= Fr(p - 1, p)
    assert d == DELTA[q]
    return d, 2 ** q, 2 ** q - 1, Fr(q * (q - 1), 3)

def lt(a, b):
    """certify a<b: T if a.hi<b.lo, F if a.lo>=b.hi, else ?"""
    if a.b < b.a: return 'T'
    if a.a >= b.b: return 'F'
    return '?'

def le(a, b):
    if a.b <= b.a: return 'T'
    if a.a > b.b: return 'F'
    return '?'

def AND(*xs):
    if 'F' in xs: return 'F'
    if '?' in xs: return '?'
    return 'T'

def OR(*xs):
    if 'T' in xs: return 'T'
    if '?' in xs: return '?'
    return 'F'

class Row:
    def __init__(self, q, ex, c, n, M=None, Nstar=1000):
        self.q, self.ex = q, ex
        c = Fr(c)
        self.c = c
        n = Fr(n)
        if M is None:
            M = c * n * n
        M = Fr(M)
        self.n, self.M = n, M
        self.delta, self.u, self.e, self.P2 = consts(q)
        kmax = n + ex
        self.kmax = kmax
        Mi = I(M)
        self.Mi = Mi
        self.tau = I(M / (2 * n))
        yo = M / (2 * n - 1)
        self.yo = I(yo)
        X = 1 / cbrt(Mi)
        sigma = iv.sqrt(Mi / I(kmax))
        eta = imin(1 / sigma, X / (1 - X))
        omega = cbrt((1 + 1 / sigma) / Mi)
        omegap = imin(omega, 1 / (cbrt(Mi) - 1))
        self.X, self.sigma, self.eta, self.omegap = X, sigma, eta, omegap
        kmin = I(yo)
        Lmin = q * (I(yo) - 1)
        lamn = I(kmax / (2 * n))
        A0 = 1 + eta
        A1 = q / kmin
        Ns = Fr(Nstar)
        tst = c * Ns / (2 * (Ns + ex))
        bst = q * c * Ns * Ns / ((2 * Ns - 1) * (Ns + ex))
        self.tst, self.bst = tst, bst
        ts, bs = I(tst), I(bst)
        self.a0 = I(kmax) * omegap ** 2 + lamn * A0 ** 2
        self.a1 = 1 + (2 * q - 1) * omegap + 2 * lamn * A0 * A1 - ts / 2
        self.a2 = I(self.P2) + q * (q - 1) / kmin + lamn * A1 ** 2 - bs * (bs - ts) / 2
        self.Lmin = Lmin

    def C1(self, T, b_half=True):
        T = Fr(T)
        x = 1 / I(T)
        a0, a1, a2 = self.a0, self.a1, self.a2
        fT = a0 + a1 * x + a2 * x * x
        one = iv.mpf(1)
        res = AND(lt(a0, one), lt(fT, one))
        # vertex
        if a2.b < 0:
            xv = -a1 / (2 * a2)
            if xv.a > 0 and xv.b < x.a:
                fv = a0 - a1 * a1 / (4 * a2)
                res = AND(res, lt(fv, one))
            elif xv.b <= 0 or xv.a >= x.b:
                pass
            else:
                res = AND(res, '?') if res != 'F' else res
        elif a2.a < 0:
            res = AND(res, '?') if res != 'F' else res
        if b_half:
            res = AND(res, 'T' if self.bst >= Fr(1, 2) else 'F')
        return res

    def C2(self, T, lam):
        T = Fr(T); lam = Fr(lam)
        U = lam + (1 - lam) * self.u
        b = self.e + 1 - U / 2
        Yh = (I(T) * I(self.kmax) - self.Lmin) * (1 + self.eta)
        zero = iv.mpf(0)
        r0 = le(Yh, zero)
        if r0 == 'T':
            return 'T'
        if r0 == '?':
            return '?'
        # Yh > 0 certified
        tau = self.tau
        twotau = 2 * tau
        if Yh.a >= twotau.b:
            Psi = tau * (Yh - tau)
        elif Yh.b < twotau.a:
            Psi = Yh * Yh / 4
        else:
            Psi = imax(tau * (Yh - tau), Yh * Yh / 4)  # continuous; hull
            Psi = iv.mpf([min((tau * (Yh - tau)).a, (Yh * Yh / 4).a), max((tau * (Yh - tau)).b, (Yh * Yh / 4).b)])
        th = Psi / (2 * self.Mi)
        kappa = I(self.delta) * (1 - th * I(1 - lam)) - th * I(lam)
        k1 = lt(zero, kappa)
        Mi = self.Mi
        lhs = imax((self.e + 1) * iv.sqrt(Yh), I(U) / 2 * Yh / sixth(Mi) + I(b) * sixth(Mi))
        k2 = le(lhs, kappa * iv.sqrt(Mi))
        return AND(k1, k2)

    def ok(self, T, lam, b_half=True):
        return AND(self.C1(T, b_half), self.C2(T, lam))

LAMS = [Fr(0), Fr(1, 4), Fr(1, 2), Fr(3, 4), Fr(1)]

def grid(Tlo, Thi):
    return [Fr(i, 100) for i in range(int(Tlo * 100), int(Thi * 100) + 1)]
