"""Turn a Collatz-Wielandt upper bound on rho(T_{m,k}) (printed by ice_tm as an exact
hex double, already rounded up) into a decimal upper bound D on W = rho^(1/(mk)),
checked with exact rationals: D^(mk) >= bound.
Usage: python3 certify.py res_MxK.txt [places]"""
import sys, re
from fractions import Fraction
from decimal import Decimal, getcontext, ROUND_CEILING
txt = open(sys.argv[1]).read()
places = int(sys.argv[2]) if len(sys.argv) > 2 else 10
m, k = map(int, re.search(r"m=(\d+) k=(\d+)", txt).groups())
h = re.search(r"CW_UPPER_HEX (\S+)", txt).group(1)
B = Fraction(float.fromhex(h))          # exact value of the double
n = m * k
getcontext().prec = 50
approx = Decimal(B.numerator) / Decimal(B.denominator)
D = (approx ** (Decimal(1) / n)).quantize(Decimal(10) ** -places, rounding=ROUND_CEILING)
# make sure D is a valid upper bound (exact check), step up if needed; then tighten
q = Fraction(D)
step = Fraction(1, 10 ** places)
while q ** n < B: q += step
while (q - step) ** n >= B: q -= step
assert q ** n >= B
print(f"{m}x{k}: rho <= {h} = {float(B)!r};  W <= {Decimal(q.numerator)/Decimal(q.denominator)}  (exact check D^{n} >= bound: True)")
