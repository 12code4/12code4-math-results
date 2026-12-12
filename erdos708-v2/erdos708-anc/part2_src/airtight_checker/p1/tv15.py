# max TV over 15-subsets of GS(M;28) (Def. dW, W'-packing) containing M, M in {114,117,120}
import sys
from appA import factor
def is_comp(q): return q>=4 and any(q%i==0 for i in range(2,int(q**0.5)+1))
def wpack(d,M,r):
    f=factor(d)
    if sum(f.values())<=2: return True
    comps1=[q for q in range(4,M//(r+1)+1) if is_comp(q)]
    comps2=[q for q in range(4,M//(r+2)+1) if is_comp(q)]
    primes=[p for p in range(2,M+1) if all(p%i for i in range(2,int(p**0.5)+1))]
    # s=1,m<=1 ; s=2,m=0 ; s=1,m=0
    for q in comps1:
        if q%d==0: return True
        for p in primes:
            if (q*p)%d==0: return True
        for q2 in comps2:
            if q2<=q and (q*q2)%d==0: return True
    return False
def vp(t,p):
    v=0
    while t%p==0: t//=p; v+=1
    return v
for M in [114,117,120]:
    r=28
    GS=[d for d in range(2,M+1) if not wpack(d,M,r)]
    print(M,'|GS|=',len(GS), 'M in GS', M in GS)
    small=[2,3,5,7]
    tops={p:sorted([vp(t,p) for t in range(1,M+1) if t%p==0],reverse=True) for p in small}
    def m(p,e):
        s=0
        for k,v in enumerate(tops[p]):
            if s>=e: return k
            s+=v
        assert s>=e; return len(tops[p])
    def vec(a):
        f=factor(a); add=sum(k for p,k in f.items() if p>7)
        assert all(k==1 for p,k in f.items() if p>7)
        return tuple(f.get(p,0) for p in small), add
    others=[d for d in GS if d!=M]
    v0,a0=vec(M)
    layer={v0:a0}
    # choose 14 from others: DP over items, states (count, vec)
    dp=[dict() for _ in range(15)]; dp[0][v0]=a0
    for d in others:
        vd,ad=vec(d)
        for c in range(13,-1,-1):
            src=dp[c]; dst=dp[c+1]
            for v,a in src.items():
                w=tuple(x+y for x,y in zip(v,vd)); na=a+ad
                if dst.get(w,-1)<na: dst[w]=na
    best=max(a+sum(m(p,e) for p,e in zip(small,v)) for v,a in dp[14].items())
    print('  max TV over 15-subsets containing M:',best, ' states:',len(dp[14]))
    if M==114:
        W=[27,36,54,63,66,72,78,81,88,90,96,99,102,108,114]
        assert all(w in GS for w in W)
        e={}
        for w in W:
            for p,k in factor(w).items(): e[p]=e.get(p,0)+k
        print('  witness TV:',sum((m(p,k) if p<=7 else k) for p,k in e.items()))
