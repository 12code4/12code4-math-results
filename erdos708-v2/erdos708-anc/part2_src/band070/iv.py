# band070: small outward-rounded interval arithmetic on IEEE doubles (each result widened by one ulp per side;
# + - * / sqrt are correctly rounded in IEEE, so one ulp outward encloses the exact result).  Cube roots are
# verified by cubing.  Fractions are converted outward.  Used by d3l_A.py (checker A).
import math
from fractions import Fraction as F
_dn = lambda x: math.nextafter(x, -math.inf)
_up = lambda x: math.nextafter(x, math.inf)

class I:
    __slots__ = ('lo', 'hi')
    def __init__(s, lo, hi=None):
        s.lo = lo; s.hi = lo if hi is None else hi
        assert s.lo <= s.hi, (s.lo, s.hi)
    def __repr__(s): return '[%.17g, %.17g]' % (s.lo, s.hi)
    def __add__(a, b): b = cv(b); return I(_dn(a.lo + b.lo), _up(a.hi + b.hi))
    __radd__ = __add__
    def __neg__(a): return I(-a.hi, -a.lo)
    def __sub__(a, b): b = cv(b); return I(_dn(a.lo - b.hi), _up(a.hi - b.lo))
    def __rsub__(a, b): return cv(b) - a
    def __mul__(a, b):
        b = cv(b); p = (a.lo * b.lo, a.lo * b.hi, a.hi * b.lo, a.hi * b.hi)
        return I(_dn(min(p)), _up(max(p)))
    __rmul__ = __mul__
    def __truediv__(a, b):
        b = cv(b); assert b.lo > 0 or b.hi < 0, 'division by interval containing 0'
        p = (a.lo / b.lo, a.lo / b.hi, a.hi / b.lo, a.hi / b.hi)
        return I(_dn(min(p)), _up(max(p)))
    def __rtruediv__(a, b): return cv(b) / a
    def sq(a):
        if a.lo >= 0: return I(_dn(a.lo * a.lo), _up(a.hi * a.hi))
        if a.hi <= 0: return I(_dn(a.hi * a.hi), _up(a.lo * a.lo))
        return I(0.0, _up(max(a.lo * a.lo, a.hi * a.hi)))
    def mid(a): return 0.5 * (a.lo + a.hi)

def cv(x):
    if isinstance(x, I): return x
    if isinstance(x, F):
        f = float(x)
        return I(f) if F(f) == x else I(_dn(f), _up(f))
    if isinstance(x, int):
        f = float(x); assert F(f) == x; return I(f)
    if isinstance(x, float): return I(x)
    raise TypeError(type(x))

def sqrt(a):
    a = cv(a); assert a.lo >= 0
    return I(max(0.0, _dn(math.sqrt(a.lo))), _up(math.sqrt(a.hi)))

def _cb_lo(x):
    r = x ** (1.0 / 3.0)
    for _ in range(4): r = _dn(r)
    while (I(r) * I(r) * I(r)).hi > x: r = _dn(r)
    return r
def _cb_hi(x):
    r = x ** (1.0 / 3.0)
    for _ in range(4): r = _up(r)
    while (I(r) * I(r) * I(r)).lo < x: r = _up(r)
    return r
def cbrt(a):
    a = cv(a); assert a.lo > 0
    return I(_cb_lo(a.lo), _cb_hi(a.hi))
def imin(a, b): a, b = cv(a), cv(b); return I(min(a.lo, b.lo), min(a.hi, b.hi))
def imax(a, b): a, b = cv(a), cv(b); return I(max(a.lo, b.lo), max(a.hi, b.hi))
def pos(a): a = cv(a); return I(max(0.0, a.lo), max(0.0, a.hi))
def meet(a, b):
    lo, hi = max(a.lo, b.lo), min(a.hi, b.hi)
    assert lo <= hi, 'empty intersection: enclosure bug'
    return I(lo, hi)
