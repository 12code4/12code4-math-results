from fractions import Fraction as F
from math import isqrt, gcd
import pickle
from collections import defaultdict
tab=pickle.load(open('R0.pkl','rb'))
def spf(d):
    p=2
    while p*p<=d:
        if d%p==0: return p
        p+=1
    return d
def ceil_sqrt(x):
    r=isqrt(x); return r if r*r==x else r+1
def gamma(d,M):
    # largest proper divisor g of d with 2g^2<=M and (3g^2<=M if g==d/2)
    best=0
    for g in range(1,d):
        if d%g==0 and 2*g*g<=M and not (2*g==d and 3*g*g>M):
            best=g
    return best
def admissible(n,M):
    out=[]
    # d>Y=M/n, d=p*u with p=spf(d)<=u<=n-1, u<=q_d
    for d in range(M//n+1, M+1):
        if d*n<=M: continue
        p=spf(d)
        if p==d: continue
        u=d//p
        if u<p or u>n-1: continue
        q=M//d
        if u>q: continue
        out.append((d,p,u,q))
    return out
def lcm(a,b): return a*b//gcd(a,b)
fails=defaultdict(list); minslack=None; Qpfail=[]
for n in range(15,65):
    for M in range(n*n, tab[n]**2):
        Y=F(M,n); fY=M//n
        sig=ceil_sqrt(fY+1)
        adm=admissible(n,M)
        info={d:(p,u,q) for d,p,u,q in adm}
        for d,p,u,q in adm:
            g=gamma(d,M); rho=F(g,d); th=rho+(1+rho)/sig
            Qd= th<1 and th*(n-q+u-1)<=u-1
            if Qd: continue
            fails[n].append((M,d))
            # Q'_d
            items=[]
            for e,(pe,ue,qe) in info.items():
                if e==d or e%d==0 or d%e==0: continue
                L=lcm(d,e); w=F(-(-M//L),qe); cap=qe-ue+1
                items.append((w,cap))
            items.sort(key=lambda t:-t[0])
            def W(k):
                s=F(0)
                for w,c in items:
                    if k<=0: break
                    t=min(c,k); s+=w*t; k-=t
                return s
            ok=True
            for m in range(1,min(q-u+1,n)+1):
                sl=q-m-W(n-m)
                if not sl>0: ok=False; Qpfail.append((n,M,d,m))
                if minslack is None or sl<minslack[0]: minslack=(sl,n,M,d,m)
tot=sum(len(v) for v in fails.values())
print('total Q_d failures',tot)
for n in sorted(fails):
    Ms=[M for M,d in fails[n]]; ds=sorted(set(d for M,d in fails[n]))
    print(n,len(fails[n]),min(Ms),max(Ms),ds)
print('Qprime failures',Qpfail[:5],'minslack',minslack)
