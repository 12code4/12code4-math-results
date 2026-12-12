from fractions import Fraction as F
from math import isqrt, gcd
from functools import lru_cache
def primes(N):
    s=bytearray([1])*(N+1); s[0]=s[1]=0
    for i in range(2,isqrt(N)+1):
        if s[i]: s[i*i::i]=bytearray(len(s[i*i::i]))
    return [i for i in range(N+1) if s[i]]
def spf(d):
    p=2
    while p*p<=d:
        if d%p==0: return p
        p+=1
    return d
r_m,r_p,k_m=F(57735,100000),F(577351,1000000),F(866025,1000000)
def R0(n):
    sbar=F(isqrt(n*10**12)+1,10**6)
    ps=[p for p in primes(n) if 3<=p<n]
    R=n
    while True:
        e=sbar/R
        ok=e<=F(1,2)
        if ok:
            t=F(1,2)+F(3,2)*e
            ok=F(2,5)<=t<1 and R*(r_m-t*(r_p+1-k_m))>=1
        if ok:
            t=F(1,3)+F(4,3)*e
            ok=6*t*t-6*t+1<0 and 2*R*R*t*(1-t)>=(1+t*R)**2
        if ok:
            for p in ps:
                t=F(1,p)+(1+F(1,p))*e
                if (F(1,p)<=t<F(3,4) and 4*R*R*t*(1-t)>=p*(1+t*R)**2) or (p-t*n-1>=0): continue
                ok=False;break
        if ok: return R
        R+=1
tab={n:R0(n) for n in range(15,81)}
print([tab[n] for n in range(15,65)]); print('R0=n for 65..80:',all(tab[n]==n for n in range(65,81)))
paper=[26,27,27,28,29,30,30,31,31,32,32,33,33,34,34,35,35,36,36,37,37,38,38,40,42,44,46,49,50,50,51,51,52,52,53,53,54,54,54,55,57,59,61,62,63,63,64,64,64,65]
print('matches paper:',[tab[n] for n in range(15,65)]==paper, 'max #M:',max(tab[n]**2-n*n for n in range(15,65)))
import pickle; pickle.dump(tab,open('R0.pkl','wb'))
