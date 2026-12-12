# Rational interval arithmetic with outward-rounded k-th roots (exact Fractions). Shared helper of checker A.
import math
from fractions import Fraction as F
BITS = 200
def iroot(a, k):                      # floor(a^(1/k)) for an integer a >= 0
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
        assert s.lo <= s.hi, (s.lo, s.hi)
    @staticmethod
    def c(x): return x if isinstance(x, I) else I(x)
    def __add__(s, o): o = I.c(o); return I(s.lo + o.lo, s.hi + o.hi)
    __radd__ = __add__
    def __neg__(s): return I(-s.hi, -s.lo)
    def __sub__(s, o): return s + (-I.c(o))
    def __rsub__(s, o): return I.c(o) - s
    def __mul__(s, o):
        o = I.c(o); p = (s.lo * o.lo, s.lo * o.hi, s.hi * o.lo, s.hi * o.hi); return I(min(p), max(p))
    __rmul__ = __mul__
    def inv(s):
        assert s.lo > 0 or s.hi < 0
        return I(1 / s.hi, 1 / s.lo)
    def __truediv__(s, o): return s * I.c(o).inv()
    def __rtruediv__(s, o): return I.c(o) * s.inv()
    def root(s, k):
        assert s.lo >= 0
        S = 1 << (k * BITS)
        return I(F(iroot(math.floor(s.lo * S), k), 1 << BITS), F(iroot(math.ceil(s.hi * S), k) + 1, 1 << BITS))
    def sqrt(s): return s.root(2)
    def __repr__(s): return '[%.12g, %.12g]' % (float(s.lo), float(s.hi))
def imin(a, b): a, b = I.c(a), I.c(b); return I(min(a.lo, b.lo), min(a.hi, b.hi))
def imax(a, b): a, b = I.c(a), I.c(b); return I(max(a.lo, b.lo), max(a.hi, b.hi))
def lt(a, b):                         # certified a < b: True / False / None (undecided)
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
def qmax(a0, a1, a2, X):              # exact max of a0 + a1 t + a2 t^2 over t in [0, X], rational coefficients
    c = [a0, a0 + a1 * X + a2 * X * X]
    if a2 < 0:
        v = -a1 / (2 * a2)
        if 0 < v < X: c.append(a0 + a1 * v + a2 * v * v)
    return max(c)
def qsup_lt1(a0, a1, a2, X):
    # sup_{t in [0,X]} (a0 + a1 t + a2 t^2) < 1 with interval coefficients: for t >= 0 the quadratic lies between the
    # all-lo and the all-hi quadratics, whose maxima are exact.
    if qmax(a0.hi, a1.hi, a2.hi, X) < 1: return True
    if qmax(a0.lo, a1.lo, a2.lo, X) >= 1: return False
    return None
def Psi(Z, tau):                      # tau(Z - tau) if Z >= 2 tau else Z^2/4: nondecreasing in Z and in tau
    def p(z, t): return t * (z - t) if z >= 2 * t else z * z / 4
    return I(p(Z.lo, tau.lo), p(Z.hi, tau.hi))
