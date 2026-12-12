# Fresh referee (2026-12-05): minimal rigorous interval arithmetic on IEEE doubles.
# Every basic operation is correctly rounded to nearest (IEEE 754, math.sqrt included), so widening each result by one
# ulp outward (math.nextafter) gives a valid enclosure.  Rationals enter through iv_q (float(Fraction) is correctly
# rounded).  Cube roots of rationals are verified exactly with Fractions.
import math
from fractions import Fraction as F
INF = math.inf
_dn = lambda x: math.nextafter(x, -INF)
_up = lambda x: math.nextafter(x, INF)

class Iv:
    __slots__ = ('lo', 'hi')
    def __init__(self, lo, hi=None):
        self.lo = lo; self.hi = lo if hi is None else hi
    def __add__(s, o):
        o = _c(o); return Iv(_dn(s.lo + o.lo), _up(s.hi + o.hi))
    __radd__ = __add__
    def __sub__(s, o):
        o = _c(o); return Iv(_dn(s.lo - o.hi), _up(s.hi - o.lo))
    def __rsub__(s, o): return _c(o) - s
    def __neg__(s): return Iv(-s.hi, -s.lo)
    def __mul__(s, o):
        o = _c(o); p = (s.lo * o.lo, s.lo * o.hi, s.hi * o.lo, s.hi * o.hi)
        return Iv(_dn(min(p)), _up(max(p)))
    __rmul__ = __mul__
    def __truediv__(s, o):
        o = _c(o)
        if o.lo <= 0 <= o.hi: raise ZeroDivisionError('interval division by an interval containing 0')
        p = (s.lo / o.lo, s.lo / o.hi, s.hi / o.lo, s.hi / o.hi)
        return Iv(_dn(min(p)), _up(max(p)))
    def __rtruediv__(s, o): return _c(o) / s
    def sq(s):
        if s.lo >= 0: return Iv(_dn(s.lo * s.lo), _up(s.hi * s.hi))
        if s.hi <= 0: return Iv(_dn(s.hi * s.hi), _up(s.lo * s.lo))
        return Iv(0.0, _up(max(s.lo * s.lo, s.hi * s.hi)))
    def __repr__(s): return '[%.17g, %.17g]' % (s.lo, s.hi)

def _c(o):
    if isinstance(o, Iv): return o
    if isinstance(o, F): return iv_q(o)
    if isinstance(o, int):
        f = float(o)
        if f == o: return Iv(f, f)
        return iv_q(F(o))
    if isinstance(o, float): return Iv(o, o)
    raise TypeError(type(o))

def iv_q(q):
    f = float(q)
    if F(f) == q: return Iv(f, f)
    return Iv(_dn(f), _up(f))

def isqrt_iv(x):
    x = _c(x)
    if x.lo < 0: raise ValueError
    return Iv(_dn(math.sqrt(x.lo)), _up(math.sqrt(x.hi)))

def cbrt_q(q):
    """enclosure of q^(1/3) for a positive rational q, verified exactly."""
    q = F(q); f = float(q) ** (1.0 / 3)
    lo, hi = f * (1 - 1e-13), f * (1 + 1e-13)
    while F(lo) ** 3 > q: lo = lo * (1 - 1e-13)
    while F(hi) ** 3 < q: hi = hi * (1 + 1e-13)
    return Iv(lo, hi)

def imin(a, b): a, b = _c(a), _c(b); return Iv(min(a.lo, b.lo), min(a.hi, b.hi))
def imax(a, b): a, b = _c(a), _c(b); return Iv(max(a.lo, b.lo), max(a.hi, b.hi))
