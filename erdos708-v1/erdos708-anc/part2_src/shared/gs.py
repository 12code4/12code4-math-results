# Own code. GS(M;r) by definition: d not W'-packable at (r,2).
import sys
from math import isqrt
def spf_sieve(N):
    spf=list(range(N+1))
    for i in range(2,isqrt(N)+1):
        if spf[i]==i:
            for j in range(i*i,N+1,i):
                if spf[j]==j: spf[j]=i
    return spf
def factor(d,spf):
    f=[]
    while d>1:
        p=spf[d]; f.append(p); d//=p
    return f
def divisors(d,spf):
    ds=[1]
    fs=factor(d,spf)
    i=0
    while i<len(fs):
        p=fs[i]; e=0
        while i<len(fs) and fs[i]==p: e+=1;i+=1
        ds=[x*p**j for x in ds for j in range(e+1)]
    return sorted(ds)
def packable(d,M,r,spf):
    """d | q1 q2 (pieces), s+m<=2; composite pieces sorted decreasing q_(i)<=M/(r+i); primes free."""
    fs=factor(d,spf)
    if len(fs)<=2: return True
    if d*(r+1)<=M: return True
    isprime=lambda x: x>1 and spf[x]==x
    for a in divisors(d,spf):
        b=d//a
        if a<b or b==1: continue
        # a>=b>1
        pa,pb=isprime(a),isprime(b)
        if pa and pb: return True
        if pb and not pa:
            if a*(r+1)<=M: return True
        elif pa and not pb:
            if b*(r+1)<=M: return True
        else:
            if a*(r+1)<=M and b*(r+2)<=M: return True
    return False
def in_GS(d,M,r,spf): return not packable(d,M,r,spf)
def gap_test(d,M,r,spf):
    """Lemma GS necessary conditions (the 'sufficient computational test' of the brief)"""
    fs=factor(d,spf)
    if len(fs)<3 or d*(r+1)<=2*M or max(fs)>r: return False
    for a in divisors(d,spf):
        if a*M>=(r+1)*d and a*(r+2)<=M: return False
    return True
def beta(a,M,n,spf):
    for x in divisors(a,spf):
        if x*2*n>M: return x
if __name__=="__main__":
    # cross-check the two tests
    spf=spf_sieve(200000)
    for n in (5,8,12,20):
        r=2*n-2; bad=0;tot=0;g1=0;g2=0
        for M in list(range(4*n*n,4*n*n+40))+list(range(n**3//2,n**3//2+30)):
            for d in range(2,M+1):
                x=in_GS(d,M,r,spf); y=gap_test(d,M,r,spf)
                g1+=x; g2+=y
                if x!=y: bad+=1
                if x and not y: print("GS but not gap!",n,M,d)
        print(n,"GS count",g1,"gaptest count",g2,"mismatch",bad)
