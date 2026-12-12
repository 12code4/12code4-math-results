# Exact rational interval arithmetic for the xv6low checkers (checker A).  Written for these checkers; it does not
# import ref18.py or d2n5j/ia.py.  Every interval [lo, hi] has Fraction endpoints; k-th roots are rounded outward
# at 2^-BITS.  Comparisons are tri-state: True (certain), False (certainly not), None (undecided).
import math
from fractions import Fraction as Fr
BITS = 160

def _iroot(a, k):                      # floor(a^(1/k)) for an integer a >= 0
    if a < 2:
        return a
    x = 1 << -(-a.bit_length() // k)
    while True:
        y = ((k - 1) * x + a // x ** (k - 1)) // k
        if y >= x:
            break
        x = y
    while x ** k > a:
        x -= 1
    while (x + 1) ** k <= a:
        x += 1
    return x

class Iv:
    __slots__ = ('lo', 'hi')
    def __init__(self, lo, hi=None):
        self.lo = Fr(lo)
        self.hi = Fr(lo) if hi is None else Fr(hi)
        if self.lo > self.hi:
            raise ValueError('empty interval')
    @staticmethod
    def of(x):
        return x if isinstance(x, Iv) else Iv(x)
    def __add__(a, b):
        b = Iv.of(b); return Iv(a.lo + b.lo, a.hi + b.hi)
    __radd__ = __add__
    def __neg__(a):
        return Iv(-a.hi, -a.lo)
    def __sub__(a, b):
        b = Iv.of(b); return Iv(a.lo - b.hi, a.hi - b.lo)
    def __rsub__(a, b):
        return Iv.of(b) - a
    def __mul__(a, b):
        b = Iv.of(b)
        p = (a.lo * b.lo, a.lo * b.hi, a.hi * b.lo, a.hi * b.hi)
        return Iv(min(p), max(p))
    __rmul__ = __mul__
    def recip(a):
        if a.lo <= 0 <= a.hi:
            raise ZeroDivisionError('interval contains 0')
        return Iv(1 / a.hi, 1 / a.lo)
    def __truediv__(a, b):
        return a * Iv.of(b).recip()
    def __rtruediv__(a, b):
        return Iv.of(b) * a.recip()
    def __pow__(a, e):                 # small nonnegative integer powers
        r = Iv(1)
        for _ in range(e):
            r = r * a
        if e % 2 == 0 and a.lo < 0 < a.hi:
            r = Iv(0, r.hi)
        return r
    def root(a, k):
        if a.lo < 0:
            raise ValueError('root of negative')
        S = 1 << (k * BITS)
        lo = Fr(_iroot(math.floor(a.lo * S), k), 1 << BITS)
        hi = Fr(_iroot(math.ceil(a.hi * S), k) + 1, 1 << BITS)
        return Iv(lo, hi)
    def sqrt(a):
        return a.root(2)
    def __repr__(a):
        return '[%.12g, %.12g]' % (float(a.lo), float(a.hi))

def imin(a, b):
    a, b = Iv.of(a), Iv.of(b); return Iv(min(a.lo, b.lo), min(a.hi, b.hi))
def imax(a, b):
    a, b = Iv.of(a), Iv.of(b); return Iv(max(a.lo, b.lo), max(a.hi, b.hi))

def less(a, b):            # a < b ?
    a, b = Iv.of(a), Iv.of(b)
    if a.hi < b.lo: return True
    if a.lo >= b.hi: return False
    return None
def leq(a, b):             # a <= b ?
    a, b = Iv.of(a), Iv.of(b)
    if a.hi <= b.lo: return True
    if a.lo > b.hi: return False
    return None
def all3(*v):
    if any(x is False for x in v): return False
    if all(x is True for x in v): return True
    return None

def Psi(Z, tau):
    """Psi(Z) = tau (Z - tau) if Z >= 2 tau else Z^2/4; continuous and nondecreasing in Z >= 0 (tau exact)."""
    tau = Fr(tau)
    def p(z):
        return tau * (z - tau) if z >= 2 * tau else z * z / 4
    return Iv(p(max(Z.lo, Fr(0))), p(Z.hi))
