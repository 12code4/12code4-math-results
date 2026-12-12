# hall11: real-data guards for Prop V8 (several small values at M >= n^2).  Exact integers / Fractions.
# usage: v8chk.py LO HI n1,n2,.. nM   (M/n^2 in [LO,HI), nM values of M per n)
import sys, random
from fractions import Fraction as F
sys.path.insert(0,'..')
from gscore import gs_list
random.seed(11)
LO=F(sys.argv[1]); HI=F(sys.argv[2]); ns=[int(x) for x in sys.argv[3].split(',')]; nM=int(sys.argv[4])
def cnt(p,x,M): return (x+M)//p - x//p                       # multiples of p in [x+1, x+M]
def pts(ps,x,M):
    s=set()
    for p in ps:
        t=x//p+1
        while p*t<=x+M: s.add(p*t); t+=1
    return s
fail={}; tests={}
def chk(name,cond,info=None):
    tests[name]=tests.get(name,0)+1
    if not cond:
        fail[name]=fail.get(name,0)+1
        if fail[name]<=3: print("FAIL",name,info,flush=True)
minslack={}
def slack(name,val):
    if name not in minslack or val<minslack[name]: minslack[name]=val
for n in ns:
    Ms=sorted(set(int(LO*n*n)+1+((int(HI*n*n)-int(LO*n*n))*j)//nM for j in range(nM)))
    for M in Ms:
        r=2*n-2; G=gs_list(M,r); tau=F(M,2*n)
        if not G: continue
        small=set(); big={}
        for a in G:
            b=next(d for d in range(1,a+1) if a%d==0 and d>tau); c=a//b
            if b<2*n:
                small.add(b)
                if c>tau: small.add(c)
            else:
                q=next(p for p in range(2,b+1) if b%p==0); s=b//q
                chk('tau1 s<=tau, s^2>=beta, s<=M//beta',s<=tau and s*s>=b and s<=M//b and c>=s,(n,M,a))
                big[b]=s
        small=sorted(small); bigs=sorted(big)
        wins=[0,-1,-(M//2),-(M//3),random.randrange(10**9),random.randrange(10**12)]
        # (c) v does not divide beta
        for v in small:
            for b in bigs: chk('v !| beta',b%v!=0,(n,M,v,b))
        pairs=[(v,w) for i,v in enumerate(small) for w in small[i+1:]]
        if len(pairs)>400: pairs=random.sample(pairs,400)
        for (v,w) in pairs:
            L=v*w//__import__('math').gcd(v,w)
            for x in wins:
                U=cnt(v,x,M)+cnt(w,x,M)-cnt(L,x,M)
                if w%v==0:
                    chk('pair chain U>=floor(M/v)',U>=M//v,(n,M,v,w,x))
                else:
                    chk('pair U>2M/w-3',U>F(2*M,w)-3,(n,M,v,w,x)); slack('pair U-(2M/w-3)',U-F(2*M,w)+3)
                    chk('pair U>=n-2 (M>=n^2)', M<n*n or U>=n-2,(n,M,v,w,x))
            # D-structure for chains: v>M/(n+3), w=jv => j v^2 > M  (n>=8)
            if w%v==0 and v*(n+3)>M and n>=8: chk('chain jv^2>M',w*v>M,(n,M,v,w))
            # density: beta multiples outside S(v) u S(w)
            bs=bigs if len(bigs)<=12 else random.sample(bigs,12)
            for b in bs:
                for x in wins[:4]:
                    t0=x//b+1; t1=(x+M)//b; Lb=t1-t0+1
                    out=sum(1 for t in range(t0,t1+1) if (b*t)%v and (b*t)%w)
                    chk('density out>=(L-7)/6',6*out>=Lb-7,(n,M,v,w,b,x)); slack('density 6out-(L-7)',6*out-(Lb-7))
                    if Lb>=19: chk('density L>=19 => out>=2',out>=2,(n,M,v,w,b,x))
        # Triple'' on triples inside (M/k, k) for k in [n, n+3] and inside (M/k,2n) for k<=n+1
        trip=0
        for k in range(n,n+4):
            for (lo,hi) in ((F(M,k),F(k)),(F(M,k),F(2*n))):
                if hi>3*lo or (hi==2*n and k>n+1): continue
                vals=[v for v in range(int(lo)+1,int(hi)+ (0 if hi==int(hi) else 1)) if lo<v<hi]
                T=[(a,b,c) for i,a in enumerate(vals) for j,b in enumerate(vals[i+1:],i+1) for c in vals[j+1:]]
                if len(T)>300: T=random.sample(T,300)
                for (a,b,c) in T:
                    import math
                    l=lambda p,q:p*q//math.gcd(p,q)
                    if b%a==0 or c%a==0 or c%b==0:
                        # chain case: the divisible pair and the third value
                        if b%a==0: v,ww=a,c
                        elif c%a==0: v,ww=a,b
                        else: v,ww=b,a
                        E=F(1,v)+F(1,ww)-F(1,l(v,ww))
                        chk('triple chain is (v,2v)',(b%a==0 and b==2*a) or (c%a==0 and c==2*a) or (c%b==0 and c==2*b),(a,b,c))
                        chk("triple'' E'>8/(3R)",E>F(8,3)/hi,(n,M,k,a,b,c)); slack("triple'' R*E'",E*hi)
                    else:
                        E=F(1,a)+F(1,b)+F(1,c)-F(1,l(a,b))-F(1,l(a,c))-F(1,l(b,c))
                        chk("triple'' E>21/(8R)",E>F(21,8)/hi,(n,M,k,a,b,c)); slack("triple'' R*E",E*hi)
                    for x in wins[:3]:
                        Uu=len(pts((a,b,c),x,M))
                        chk("triple'' union>21M/(8R)-6",Uu>F(21*M,8)/hi-6,(n,M,k,a,b,c,x))
print("tests:",dict(sorted(tests.items())))
print("failures:",fail if fail else 0)
print("min slacks:",{k:float(v) for k,v in minslack.items()})
