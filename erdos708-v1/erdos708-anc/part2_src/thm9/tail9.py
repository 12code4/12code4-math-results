# hall12: analytic tails and X/XV at (n0, C0(n0)) for the Theorem 9 table.
import math
from fractions import Fraction as F
import xvc
rows={7:11897,8:3729,10:1686,12:1685}
for K,n0 in rows.items():
    c0=1-F(1,K*math.isqrt(n0))
    xv=(xvc.grid(xvc.X,c0,n0),xvc.grid(xvc.XV,c0,n0))
    # m2_nonchain tail: need ((6/K)x + 16 + 6/(K x))^2 <= x^2 - x/K, x = sqrt n; sufficient: a x^2 - b x - c >= 0 for x >= x1 >= 30
    a=1-F(36,K*K); b=F(1,K)+2*16*F(6,K)+2*F(6,K)*F(6,K*30); c=(16+F(6,K*30))**2   # (6/K)x*(6/(Kx))*2 = 72/K^2 <= absorbed into c below
    c+=F(72,K*K)
    x1=(b+math.sqrt(b*b+4*a*c))/(2*a)
    # m3 pair tail: 2(n^2 - n^1.5/K) >= (n+3002)(n+3005)
    nt=next(n for n in range(5000,20000) if 2*(n*n-n**1.5/K)>=(n+3002)*(n+3005))
    print("K",K,"n0",n0,"C0(n0)",c0,"X/XV grid at (n0,C0)",xv,"| m2 tail from n >=",math.ceil(x1*x1),"| m3 pair tail from n >=",nt,flush=True)
