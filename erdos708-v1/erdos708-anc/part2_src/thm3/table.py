# Theorem 3 constants. (J1) 1/T+(1+eps)(1+1/s)^2/C<=1 ; (I2) s(1-T/C)>=1/2+T/(2C).
# At n: sigma_n = least integer > sqrt(C n); k_n = least integer > n sqrt(C)/2; eps_n = max(2/sqrt(k_n),4/k_n) (rational upper bound).
# n0(C) = least n>=4 with (C-2)n^2>=n-1 and some T on the grid with (J1),(I2) at (sigma_n, eps_n). Monotone in n.
from fractions import Fraction as F
from math import isqrt
def sig(C,n):
    x=C*n; s=isqrt(x.numerator//x.denominator)
    while F(s*s)<=x: s+=1
    return s
def kmin(C,n):
    x=C*n*n/4; k=isqrt(x.numerator//x.denominator)
    while F(k*k)<=x: k+=1
    return k
def eps(k):
    rt=F(isqrt(k*10**12),10**6)   # <= sqrt(k)
    return max(2/rt,F(4,k))
def ok(C,T,s,e): return F(1)/T+(1+e)*(1+F(1,s))**2/C<=1 and s*(1-T/C)>=F(1,2)+T/(2*C)
def okn(C,n):
    if n<4 or (C-2)*n*n<n-1: return None
    s=sig(C,n); e=eps(kmin(C,n))
    for i in range(1001,2000):
        T=C*F(i,2000)
        if ok(C,T,s,e): return T
    return None
if __name__=="__main__":
    for C in [F(7,2),F(13,4),F(3),F(29,10),F(14,5),F(11,4),F(5,2),F(12,5),F(9,4),F(11,5),F(21,10),F(41,20),F(201,100)]:
        lo,hi=4,10**9
        assert okn(C,hi)
        while lo<hi:
            m=(lo+hi)//2
            if okn(C,m): hi=m
            else: lo=m+1
        T=okn(C,lo)
        print("C",float(C),"n0",lo,"T",T,float(T),"sigma_n0",sig(C,lo),"k_n0",kmin(C,lo),"eps<=%.4f"%float(eps(kmin(C,lo))),"check n0-1:",okn(C,lo-1) is None)
