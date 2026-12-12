# Second program (written separately from corB_prime.py): mpmath interval arithmetic, 40 digits.
# Independent interval check (mpmath.iv) of the finite ranges in Corollary B' and the assembly of Corollary 1'.
from mpmath import iv
from fractions import Fraction as F
iv.dps=40
E=iv.e
def I(q): q=F(q); return iv.mpf(q.numerator)/q.denominator
def lnf(r): return (1+r)*iv.log(1+r)-r*iv.log(r)
def holds(d,C,K0,eps):
    r=I(F(2*d)-F(7,2)+F(C)/d)
    L=(2*d-3)*E+I(K0)*E/d+I(eps)*E/(d*d)
    v=lnf(r)-iv.log(L)
    return v.a>0
res={}
res['i 29/20 d=2..40']=all(holds(d,F(29,20),F(7,5),0) for d in range(2,41))
res['ii 23/20 d=152..1500']=all(holds(d,F(23,20),F(53,48),F(15,4)) for d in range(152,1501))
res['ii 57/50 d=253..1500']=all(holds(d,F(57,50),F(53,48),F(15,4)) for d in range(253,1501))
bnd={2:F(115251,25000),3:F(926197,100000),4:F('14.504795'),5:F('19.735434'),6:F('25.040113'),7:F('30.385563'),
     8:F('35.755615'),9:F('41.141573'),10:F('46.538382'),11:F('51.942908'),12:F('57.353113')}
res['cor1prime d=2..12']=all((I(b)-((2*d-3)*E+7*E/(5*d))).b<0 for d,b in bnd.items())
for k,v in res.items(): print(k, 'OK' if v else 'FAIL')
def R(r): return F(1,24)/r+F(1,3)/r**2+F(1,8)/r**3
for C,K0,eps,d0 in ((F(29,20),F(7,5),0,35),(F(23,20),F(53,48),F(15,4),1500),(F(57,50),F(53,48),F(15,4),1500)):
    r=2*d0-F(7,2); print('tail C=%s from d0=%d (exact rationals):'%(C,d0), 'OK' if (C-K0)-F(eps)/d0 > d0*R(r) else 'FAIL')
print('Theorem 2 gives K0 <= 7/5 for d >= 900/71 =', float(F(15,4)/(F(7,5)-F(53,48))))
