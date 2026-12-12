import math, time
from fractions import Fraction as F
import fast, ival
for c, n in [(F(77,100),1297),(F(77,100),1296),(F(77,100),1290),(F(9,10),777),(F(9,10),776),(F(99,100),572)]:
    M = -((-c.numerator*n*n)//c.denominator)
    for ex in (False, True):
        r = {t: fast.find(t, n, M, ex) for t in fast.TYPES}
        cert = {t: (ival.cond(t, n, M, F(str(v[0])), F(str(v[1])) if v[1] is not None else 0, ex) if v else None) for t, v in r.items()}
        print(c, n, M, 'exact' if ex else 'real', r, cert)
