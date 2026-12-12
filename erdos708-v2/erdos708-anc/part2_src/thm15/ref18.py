# hall18 second checker: exact rational interval arithmetic (Fractions, outward rounding of every root), written
# from the formulas in notes.md (sections 2 and 4), not from xv18.py / d18.py.
# For each row and c it certifies
#   PASS(n0, T*, lam*)  : every condition of the row is TRUE for certain (upper bound of lhs < lower bound of rhs),
#   FAIL(n0-1, T, lam)  : for every grid point some condition is FALSE for certain,
# and reports UNDECIDED if an interval straddles (none is expected).
# usage: ref18.py   (all rows, all c)
import sys, math
from fractions import Fraction as F
BITS = 220
def iroot(a, k):                      # floor(a^(1/k)), a >= 0 integer
    if a < 2: return a
    x = 1 << ((a.bit_length() + k - 1) // k)
    while True:
        y = ((k - 1) * x + a // x ** (k - 1)) // k
        if y >= x: break
        x = y
    while x ** k > a: x -= 1
    while (x + 1) ** k <= a: x += 1
    return x
class I:
    __slots__ = ('lo', 'hi')
    def __init__(s, lo, hi=None):
        s.lo = F(lo); s.hi = F(lo if hi is None else hi)
        assert s.lo <= s.hi
    @staticmethod
    def c(x): return x if isinstance(x, I) else I(x)
    def __add__(s, o): o = I.c(o); return I(s.lo + o.lo, s.hi + o.hi)
    __radd__ = __add__
    def __neg__(s): return I(-s.hi, -s.lo)
    def __sub__(s, o): return s + (-I.c(o))
    def __rsub__(s, o): return I.c(o) - s
    def __mul__(s, o):
        o = I.c(o); p = [s.lo * o.lo, s.lo * o.hi, s.hi * o.lo, s.hi * o.hi]; return I(min(p), max(p))
    __rmul__ = __mul__
    def inv(s):
        assert s.lo > 0 or s.hi < 0, 'division by interval containing 0'
        return I(1 / s.hi, 1 / s.lo)
    def __truediv__(s, o): return s * I.c(o).inv()
    def __rtruediv__(s, o): return I.c(o) * s.inv()
    def root(s, k):                   # outward-rounded k-th root, s >= 0
        assert s.lo >= 0
        S = 1 << (k * BITS)
        lo = F(iroot(math.floor(s.lo * S), k), 1 << BITS)
        hi = F(iroot(math.ceil(s.hi * S), k) + 1, 1 << BITS)
        return I(lo, hi)
    def sqrt(s): return s.root(2)
def imin(a, b): a, b = I.c(a), I.c(b); return I(min(a.lo, b.lo), min(a.hi, b.hi))
def imax(a, b): a, b = I.c(a), I.c(b); return I(max(a.lo, b.lo), max(a.hi, b.hi))
def lt(a, b):          # tri-state a < b : True / False / None
    a, b = I.c(a), I.c(b)
    if a.hi < b.lo: return True
    if a.lo >= b.hi: return False
    return None
def le(a, b):
    a, b = I.c(a), I.c(b)
    if a.hi <= b.lo: return True
    if a.lo > b.hi: return False
    return None
def AND(*xs):
    if any(x is False for x in xs): return False
    if all(x is True for x in xs): return True
    return None
def Psi(Z, tau):       # increasing in Z and in tau (notes 2.3): enclose by the endpoints
    def p(z, t): return t * (z - t) if z >= 2 * t else z * z / 4
    return I(p(Z.lo, tau.lo), p(Z.hi, tau.hi))
def qmax(a0, a1, a2, x):   # exact max of a0 + a1 t + a2 t^2 over t in [0, x] (rationals)
    c = [a0, a0 + a1 * x + a2 * x * x]
    if a2 < 0:
        v = -a1 / (2 * a2)
        if 0 < v < x: c.append(a0 + a1 * v + a2 * v * v)
    return max(c)
def quad_lt1(a0, a1, a2, x):
    # max_{[0,x]} (a0 + a1 t + a2 t^2) < 1 with interval coefficients: for t >= 0 the function lies between the
    # quadratics with all-lo and all-hi coefficients, whose maxima are computed exactly.
    up = qmax(a0.hi, a1.hi, a2.hi, x); dn = qmax(a0.lo, a1.lo, a2.lo, x)
    if up < 1: return True
    if dn >= 1: return False
    return None
def eta_w(M, kmax):
    sig = (M / kmax).sqrt(); M3 = M.root(3); X = 1 / M3
    eta = imin(1 / sig, X / (1 - X)); w = imin(((1 + 1 / sig) / M).root(3), 1 / (M3 - 1))
    return sig, M3, eta, w
# ---------------- XV6 and X6 (notes section 2) ----------------
def XV6(n, c, T, lam):
    n = F(n); M = I(c * n * n); sig, M3, eta, w = eta_w(M, I(n))
    kmin = M / (2 * n - 1); A0 = 1 + eta; ts = F(c) / 2
    a0 = n * w * w + A0 * A0 / 2; a1 = 1 + w + A0 / kmin - ts / 2; a2 = 1 / (2 * kmin * kmin)
    c1 = AND(lt(a0, 1), quad_lt1(a0, a1, a2, 1 / F(T)))
    Lmin = kmin - 1
    if Lmin.lo >= n - 1: return c1
    assert Lmin.hi < n - 1
    Yh = (T * n - Lmin) * (1 + eta); tau = M / (2 * n)
    dl = (1 + lam) / 2; rho = lam / dl; U = 2 - lam; b = 1 + lam / 2
    Z = lambda L: (T * n - L) * (1 + eta) + 2 * rho * (L + 1)
    Zh = imax(Z(Lmin), Z(I(n - 1)))
    kap = dl * (1 - Psi(Zh, tau) / (2 * M))
    if kap.hi <= 0: return False
    m6 = M.root(6)
    lhs = imax(2 * Yh.sqrt(), U / 2 * Yh / m6 + b * m6)
    return AND(c1, lt(I(0), kap), le(lhs, kap * M.sqrt()))
def X6(n, c, T, lam=None):
    n = F(n); M = I(c * n * n); sig, M3, eta, w = eta_w(M, I(n))
    A0 = 1 + eta; ts = F(c) / 2
    a0 = n * w * w + A0 * A0 / 2; a1 = 1 - A0 * ts / 2
    c1 = AND(lt(a0, 1), lt(a0 + a1 / T, 1))
    tau = M / (2 * n); Yh = T * n * (1 + eta); th = Psi(Yh, tau) / (2 * M)
    m6 = M.root(6)
    lhs = imax(Yh.sqrt(), Yh / m6 / 2 + m6 / 2)
    return AND(c1, lt(th, 1), le(lhs, (1 - th) * M.sqrt()))
# ---------------- D1, D2c, D2n hybrid (notes section 4) ----------------
CF = {'D1': (1, 1, F(1, 2), 2, 1, F(0)), 'D2c': (3, 1, F(1, 2), 2, 1, F(0)), 'D2n': (3, 2, F(1, 3), 4, 3, F(2, 3)),
      'D2n5': (3, 2, F(1, 3), 4, 3, F(1, 2))}   # D2n5: V-V term (1/2 + 1/kmin) x^2 (notes.md 4.4)
def dbase(n, c, nm):
    ex, q, *_ = CF[nm]; n = F(n); M = I(c * n * n); kmax = n + ex
    if nm == 'D1':  kmin = M.sqrt(); Lmin = kmin - 1; yV = kmin
    elif nm == 'D2c': kmin = 2 * M / (2 * n - 1); Lmin = kmin - 1; yV = kmin
    else: kmin = M / (2 * n - 1); Lmin = q * (kmin - 1); yV = q * kmin   # D2n, D2n5
    return n, M, kmax, kmin, Lmin, yV
def D(n, c, nm, T, lam, NS):
    if n < NS: return False
    ex, q, delta, u, e, P2 = CF[nm]
    n_, M, kmax, kmin, Lmin, yV = dbase(n, c, nm)
    sig, M3, eta, w = eta_w(M, I(kmax))
    nS, MS, kS, _, _, yS = dbase(NS, c, nm)
    t1s = MS / (2 * nS) / kS; b1s = yS / kS
    cb = le(I(F(1, 2)), b1s)
    lamn = F(kmax, 2 * n_); A0 = 1 + eta; A1 = q / kmin
    a0 = kmax * w * w + lamn * A0 * A0
    a1 = 1 + (2 * q - 1) * w + 2 * lamn * A0 * A1 - t1s / 2
    a2 = P2 + (1 / kmin if nm == 'D2n5' else 0) + q * (q - 1) / kmin + lamn * A1 * A1 - b1s * (b1s - t1s) / 2
    c1 = AND(cb, lt(a0, 1), quad_lt1(a0, a1, a2, 1 / F(T)))
    Lup = I(kmax - 1) if q == 1 else I(F(4 * kmax, 3))
    if Lmin.lo >= Lup.hi: return c1
    assert Lmin.hi < Lup.lo
    Yh = (T * kmax - Lmin) * (1 + eta)
    if Yh.hi <= 0: return c1
    tau = M / (2 * n_)
    dl = lam + (1 - lam) * delta; rho = F(lam) / dl; U = lam + (1 - lam) * u; E = lam * (1 + q) + (1 - lam) * (e + 1)
    b = E - U / 2
    if nm in ('D2n', 'D2n5'):
        Z = lambda y: (T * kmax - y + 2) * (1 + eta) + 2 * rho * y
        Zh = imax(Z(M / n_), Z(I(F(5, 4) * (kmax + 2))))
    else:
        Z = lambda L: (T * kmax - L) * (1 + eta) + 2 * rho * (L + q)
        Zh = imax(Z(Lmin), Z(Lup))
    kap = dl * (1 - Psi(Zh, tau) / (2 * M))
    if kap.hi <= 0: return False
    m6 = M.root(6)
    lhs = imax(E * Yh.sqrt(), U / 2 * Yh / m6 + b * m6)
    return AND(c1, lt(I(0), kap), le(lhs, kap * M.sqrt()))
CS = ['99/100', '95/100', '9/10', '85/100', '4/5', '77/100']
LAMS = [F(i, 4) for i in range(5)]
ROWS = {  # row -> (function, grid T, grid lam, extra args, {c: (n0, T*, lam*)}) from the 60-digit runs
 'XV6': (XV6, [F(i, 100) for i in range(110, 401)], LAMS, (),
         {'99/100': (241, '259/100', 1), '95/100': (270, '259/100', 1), '9/10': (312, '129/50', 1),
          '85/100': (367, '257/100', F(3, 4)), '4/5': (429, '257/100', 1), '77/100': (479, '257/100', 1)}),
 'X6': (X6, [F(i, 100) for i in range(110, 401)], [None], (),
        {'99/100': (128, '151/50', None), '95/100': (141, '151/50', None), '9/10': (160, '151/50', None),
         '85/100': (182, '151/50', None), '4/5': (210, '151/50', None), '77/100': (230, '151/50', None)}),
 'D2n': (None, [F(i, 100) for i in range(150, 401)], LAMS, ('D2n', 500),
         {'99/100': (709, '131/50', 1), '95/100': (815, '131/50', 1), '9/10': (979, '263/100', 1),
          '85/100': (1191, '66/25', 1), '4/5': (1480, '53/20', 1), '77/100': (1687, '53/20', 1)}),
 'D2n5': (None, [F(i, 100) for i in range(150, 401)], LAMS, ('D2n5', 500),
         {'99/100': (572, '51/20', 1), '95/100': (652, '64/25', 1), '9/10': (777, '257/100', 1),
          '85/100': (940, '129/50', 1), '4/5': (1152, '259/100', 1), '77/100': (1297, '259/100', 1)}),
 'D1': (None, [F(i, 100) for i in range(150, 401)], LAMS, ('D1', 400),
        {'99/100': (400, '191/100', 0), '95/100': (400, '199/100', 0), '9/10': (400, '209/100', 0),
         '85/100': (400, '11/5', 0), '4/5': (400, '58/25', 0), '77/100': (400, '12/5', 0)}),
 'D2c': (None, [F(i, 100) for i in range(150, 401)], LAMS, ('D2c', 400),
         {'99/100': (400, '39/20', 0), '95/100': (400, '41/20', 0), '9/10': (400, '109/50', 0),
          '85/100': (400, '231/100', 0), '4/5': (400, '49/20', 0), '77/100': (400, '253/100', 0)}),
}
def ev(row, n, c, T, lam):
    f, TG, LG, ex, tab = ROWS[row]
    if f is None: return D(n, c, ex[0], T, F(lam), ex[1])
    return f(n, c, T, None if lam is None else F(lam))
if __name__ == "__main__":
    rows = sys.argv[1:] or list(ROWS)
    for row in rows:
        f, TG, LG, ex, tab = ROWS[row]
        for cs in CS:
            c = F(cs); n0, Ts, ls = tab[cs]; Ts = F(Ts)
            p = ev(row, n0, c, Ts, ls)
            spots = [ev(row, x, c, Ts, ls) for x in (n0 + 1, 2 * n0, 10 * n0, 10 ** 6)]
            if row in ('D1', 'D2c'): fl = 'n/a (n0 = N*)'
            else:
                res = [ev(row, n0 - 1, c, T, l) for T in TG for l in LG]
                fl = 'all FALSE' if all(r is False for r in res) else 'NOT certified: %d true, %d undecided' % (
                    sum(r is True for r in res), sum(r is None for r in res))
            print('%-4s c=%-7s n0=%-5d PASS(n0,T*=%s,lam*=%s): %s | spots n0+1,2n0,10n0,1e6: %s | n0-1 on %d grid pts: %s'
                  % (row, cs, n0, Ts, ls, p, all(s is True for s in spots), len(TG) * len(LG), fl), flush=True)
