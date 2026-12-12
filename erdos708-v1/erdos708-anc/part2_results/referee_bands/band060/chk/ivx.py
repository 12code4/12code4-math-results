# Referee's own interval arithmetic: Fraction endpoints, outward rounding to dyadics 2^-PB, exact integer roots.
from fractions import Fraction as F
PB = 96
S = 1 << PB

def dn(x):
    return F((x.numerator * S) // x.denominator, S)
def up(x):
    return F(-((-x.numerator * S) // x.denominator), S)

def iroot(a, k):  # floor(a^(1/k)), a >= 0 integer
    if a < 2: return a
    x = 1 << (a.bit_length() // k + 1)
    while True:
        y = ((k - 1) * x + a // x ** (k - 1)) // k
        if y >= x: break
        x = y
    while x ** k > a: x -= 1
    while (x + 1) ** k <= a: x += 1
    return x

class V:
    __slots__ = ('lo', 'hi')
    def __init__(s, lo, hi=None, exact=False):
        if hi is None: hi = lo
        lo = F(lo); hi = F(hi)
        if exact: s.lo, s.hi = lo, hi
        else: s.lo, s.hi = dn(lo), up(hi)
        assert s.lo <= s.hi, (s.lo, s.hi)
    @staticmethod
    def of(x): return x if isinstance(x, V) else V(x, x, exact=True)
    def __add__(s, o): o = V.of(o); return V(s.lo + o.lo, s.hi + o.hi)
    __radd__ = __add__
    def __neg__(s): return V(-s.hi, -s.lo, exact=True)
    def __sub__(s, o): o = V.of(o); return V(s.lo - o.hi, s.hi - o.lo)
    def __rsub__(s, o): return V.of(o) - s
    def __mul__(s, o):
        o = V.of(o); p = (s.lo * o.lo, s.lo * o.hi, s.hi * o.lo, s.hi * o.hi)
        return V(min(p), max(p))
    __rmul__ = __mul__
    def inv(s):
        assert s.lo > 0 or s.hi < 0, 'division by interval containing 0'
        return V(1 / s.hi, 1 / s.lo)
    def __truediv__(s, o): return s * V.of(o).inv()
    def __rtruediv__(s, o): return V.of(o) * s.inv()
    def sq(s):
        if s.lo >= 0: return V(s.lo ** 2, s.hi ** 2)
        if s.hi <= 0: return V(s.hi ** 2, s.lo ** 2)
        return V(0, max(s.lo ** 2, s.hi ** 2))
    def __pow__(s, k):
        assert isinstance(k, int) and k >= 1
        if k % 2 == 0: return s.sq() ** (k // 2) if k > 2 else s.sq()
        if k == 1: return s
        return V(s.lo ** k, s.hi ** k)  # odd power monotone
    def mid(s): return (s.lo + s.hi) / 2
    def __repr__(s): return '[%.15g,%.15g]' % (float(s.lo), float(s.hi))

def vmin(a, b): a = V.of(a); b = V.of(b); return V(min(a.lo, b.lo), min(a.hi, b.hi), exact=True)
def vmax(a, b): a = V.of(a); b = V.of(b); return V(max(a.lo, b.lo), max(a.hi, b.hi), exact=True)

def _rootlo(x, k):
    if x <= 0: return F(0)
    a = (x.numerator * S ** k) // x.denominator
    return F(iroot(a, k), S)
def _roothi(x, k):
    if x <= 0: return F(0)
    a = -((-x.numerator * S ** k) // x.denominator)
    r = iroot(a, k)
    if r ** k < a: r += 1
    return F(r, S)
def root(x, k):
    x = V.of(x); assert x.lo >= 0
    return V(_rootlo(x.lo, k), _roothi(x.hi, k), exact=True)

# certified comparisons: True / False / None(unknown)
def LT(a, b):
    a = V.of(a); b = V.of(b)
    if a.hi < b.lo: return True
    if a.lo >= b.hi: return False
    return None
def LE(a, b):
    a = V.of(a); b = V.of(b)
    if a.hi <= b.lo: return True
    if a.lo > b.hi: return False
    return None
def AND(*xs):
    if any(x is False for x in xs): return False
    if all(x is True for x in xs): return True
    return None
def OR(*xs):
    if any(x is True for x in xs): return True
    if all(x is False for x in xs): return False
    return None
def NOT(x): return None if x is None else (not x)
def IMPL(a, b):  # a => b
    return OR(NOT(a), b)
