"""Rational interval arithmetic (referee 276, fresh code).

Every quantity is a closed interval [lo, hi] of Python Fractions.  Results are rounded
outward to the dyadic grid 2^-P so that denominators stay bounded.  Roots are enclosed
with integer roots (math.isqrt and an integer cube root), so every enclosure is exact
rational arithmetic; no floating point is used here.
"""
from fractions import Fraction as F
from math import isqrt

P = 90
SC = 1 << P


def _dn(x):  # round down to grid
    x = F(x)
    return F((x.numerator * SC) // x.denominator, SC)


def _up(x):
    x = F(x)
    return F(-((-x.numerator * SC) // x.denominator), SC)


class I:
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None, exact=False):
        if hi is None:
            hi = lo
        lo, hi = F(lo), F(hi)
        if not exact:
            lo, hi = _dn(lo), _up(hi)
        assert lo <= hi, (lo, hi)
        self.lo, self.hi = lo, hi

    @staticmethod
    def c(x):
        """Exact point interval (no rounding)."""
        return I(x, x, exact=True)

    def __repr__(self):
        return "[%.12g, %.12g]" % (float(self.lo), float(self.hi))

    def _w(o):
        return o if isinstance(o, I) else I.c(o)

    def __add__(a, b):
        b = I._w(b)
        return I(a.lo + b.lo, a.hi + b.hi)

    __radd__ = __add__

    def __neg__(a):
        return I(-a.hi, -a.lo, exact=True)

    def __sub__(a, b):
        b = I._w(b)
        return I(a.lo - b.hi, a.hi - b.lo)

    def __rsub__(a, b):
        return I._w(b) - a

    def __mul__(a, b):
        b = I._w(b)
        p = (a.lo * b.lo, a.lo * b.hi, a.hi * b.lo, a.hi * b.hi)
        return I(min(p), max(p))

    __rmul__ = __mul__

    def __truediv__(a, b):
        b = I._w(b)
        assert b.lo > 0 or b.hi < 0, "division by interval containing 0"
        return a * I(1 / b.hi, 1 / b.lo) if b.lo > 0 else a * I(1 / b.hi, 1 / b.lo)

    def __rtruediv__(a, b):
        return I._w(b) / a

    def sq(a):
        if a.lo >= 0:
            return I(a.lo * a.lo, a.hi * a.hi)
        if a.hi <= 0:
            return I(a.hi * a.hi, a.lo * a.lo)
        return I(0, max(a.lo * a.lo, a.hi * a.hi))

    def pw(a, k):
        assert a.lo >= 0
        return I(a.lo ** k, a.hi ** k)


def sqrt_lo(x):
    """Largest grid point <= sqrt(x), x >= 0 rational."""
    x = F(x)
    # floor(sqrt(x) * SC) = isqrt(floor(x * SC^2))
    return F(isqrt((x.numerator * SC * SC) // x.denominator), SC)


def sqrt_hi(x):
    x = F(x)
    v = sqrt_lo(x)
    if v * v == x:
        return v
    return v + F(1, SC)


def cbrt_lo(x):
    x = F(x)
    N = (x.numerator * SC ** 3) // x.denominator
    r = icbrt_exact(N)
    return F(r, SC)


def icbrt_exact(N):
    lo, hi = 0, 1 << (N.bit_length() // 3 + 2)
    while lo < hi:
        mid = (lo + hi + 1) // 2
        if mid * mid * mid <= N:
            lo = mid
        else:
            hi = mid - 1
    return lo


def cbrt_hi(x):
    v = cbrt_lo(x)
    if v ** 3 == F(x):
        return v
    return v + F(1, SC)


def isqrt_I(a):
    """Interval enclosure of sqrt over a >= 0."""
    return I(sqrt_lo(a.lo), sqrt_hi(a.hi), exact=True)


def icbrt_I(a):
    return I(cbrt_lo(a.lo), cbrt_hi(a.hi), exact=True)


def imin(a, b):
    return I(min(a.lo, b.lo), min(a.hi, b.hi), exact=True)


def imax(a, b):
    return I(max(a.lo, b.lo), max(a.hi, b.hi), exact=True)
