from math import comb
def factor(d):
    f={};p=2
    while p*p<=d:
        while d%p==0: f[p]=f.get(p,0)+1; d//=p
        p+=1
    if d>1: f[d]=f.get(d,0)+1
    return f
def divisors(d):
    ds=[1]
    for p,e in factor(d).items():
        ds=[x*p**k for x in ds for k in range(e+1)]
    return ds
def packable(d,M,r):
    f=factor(d)
    if sum(f.values())<=2: return True
    P=max(f)
    if (d//P)*(r+1)<=M: return True
    for e in divisors(d):
        if (r+1)*d<=M*e and e*(r+2)<=M: return True
    return False
def packable_def(d,M,r):
    # brute force over definition with k=2
    f=factor(d)
    if sum(f.values())<=2: return True
    for p in f:
        if (d//p)*(r+1)<=M: return True
    if d*(r+1)<=M: return True
    for a in divisors(d):
        b=d//a
        if a<2 or b<2: continue
        hi,lo=max(a,b),min(a,b)
        if hi*(r+1)<=M and lo*(r+2)<=M: return True
    return False
res={}
for n in range(2,15):
    r=2*n-2; cnt=0; sizes=[]
    for M in range(2,r*r*(r+2)):
        if packable(M,M,r): continue
        GS=[d for d in range(2,M+1) if not packable(d,M,r)]
        if len(GS)>=n: cnt+=1; sizes.append((M,len(GS)))
        if n<=6:
            for d in range(2,M+1): assert packable(d,M,r)==packable_def(d,M,r)
    res[n]=(cnt,sizes)
    print(n,cnt,max((s for _,s in sizes),default=0))
import pickle; pickle.dump(res,open('gsA.pkl','wb'))
