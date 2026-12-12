# (I1) 1/T+(1+(1+1/s)^2)/C<=1 ; (I2) s(1-T/C)>=1/2+T/(2C). least integer sigma0 over T grid; n0=ceil(sigma0^2/C)
from fractions import Fraction as F
import math
def ok(C,T,s): return F(1)/T+(1+(1+F(1,s))**2)/C<=1 and s*(1-T/C)>=F(1,2)+T/(2*C)
for C in [F(4),F(39,10),F(15,4),F(7,2),F(13,4),F(16,5),F(31,10),F(61,20),F(301,100)]:
    best=None
    for i in range(1,2000):
        T=C*F(i,2000)
        if T<=1: continue
        lo,hi=1,10**7
        if not ok(C,T,hi): continue
        while lo<hi:
            m=(lo+hi)//2
            if ok(C,T,m): hi=m
            else: lo=m+1
        if best is None or lo<best[0]: best=(lo,T)
    s0,T=best
    print("C",float(C),"T",T,float(T),"sigma0",s0,"n0",max(4,math.ceil(F(s0*s0)/C)), "check",ok(C,T,s0))
