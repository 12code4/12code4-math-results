# m1(c): least B(A-1)+1 over A with (A+1)c > 8, B least with (A/(A-1))^B >= 4/c  (Lemma I_A step of Prop V''' (W1), valid for any c>0)
from fractions import Fraction as F
import math
for c in [F(1),F(9,10),F(3,4),F(1,2),F(1,3),F(1,4)]:
    best=None
    for A in range(2,400):
        if (A+1)*c<=8: continue
        rho=F(A,A-1); B=1
        while rho**B<4/c: B+=1
        m1=B*(A-1)+1
        if best is None or m1<best[0]: best=(m1,A,B)
    m1=best[0]; K=2**(m1-2)-1   # E_{m1-1}
    print(f"c={c}: m1={m1} (A={best[1]}, B={best[2]}); Gm up to m1-1 needs floor(a*/(2n-1)) >= 2^(m1-2)-1, i.e. n >~ 32*4^(m1-2)/c^3 = 2^{math.log2(32/float(c)**3)+2*(m1-2):.0f}")
