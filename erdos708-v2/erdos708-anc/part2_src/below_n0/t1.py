import time
from fractions import Fraction as F
import cnt
for c, n in [(F(77,100),764),(F(77,100),763),(F(77,100),700),(F(9,10),415),(F(9,10),414),(F(9,10),300),(F(77,100),200)]:
    M = -((-c.numerator*n*n)//c.denominator)
    t=time.time(); r = cnt.ok(n, M); print(c, n, M, r, cnt.config(n,M), '%.2fs'%(time.time()-t))
