import sys, gzip, numpy as np
from fractions import Fraction
vec=sys.argv[1]; tag=sys.argv[2]; n=int(sys.argv[3]); claim=sys.argv[4]
P1=(1<<61)-1; P2=(1<<62)-57
V=np.frombuffer(gzip.open(vec,'rb').read(),dtype='<u8'); N=1<<n; assert V.size==N
Vi=[int(x) for x in V]
assert min(Vi)>=1
maxV=max(Vi); print("minV",min(Vi),"maxV",maxV,"maxV<=2^62",maxV<=1<<62, "log2maxV",maxV.bit_length())
bound=(1<<(3*n))*maxV          # sum_a T(b,a) <= 2^(#edges)
assert bound < P1*P2, "CRT range insufficient"
r1=np.load(tag+'.r1.npy',allow_pickle=True); r2=np.load(tag+'.r2.npy',allow_pickle=True)
inv=pow(P1,-1,P2)
TV=[int(a)+P1*(((int(b)-int(a))*inv)%P2) for a,b in zip(r1,r2)]
pc=[bin(i).count('1') for i in range(N)]
# exact max per sector
best={}
for b in range(N):
    p=pc[b]; x=TV[b]; v=Vi[b]
    if p not in best or x*best[p][1] > best[p][0]*v: best[p]=(x,v,b)
mx=None
for p in sorted(best):
    x,v,b=best[p]; f=Fraction(x,v)
    print(p, b, f"{f.numerator}/{f.denominator}", float(f))
    if mx is None or f>mx[0]: mx=(f,p,b)
f,p,b=mx
print("overall max", f, float(f), "sector",p,"b",b)
cnt=sum(1 for i in range(N) if TV[i]*f.denominator==f.numerator*Vi[i]); 
print("attained at",cnt,"states, sectors",sorted(set(pc[i] for i in range(N) if TV[i]*f.denominator==f.numerator*Vi[i])))
# verify every state <= max exactly
assert all(TV[i]*f.denominator<=f.numerator*Vi[i] for i in range(N))
D=Fraction(claim); D0=D-Fraction(1,10**10)
print("claim^n >= max:", D**n>=f, "  (claim-1e-10)^n >= max:", D0**n>=f)
# lower bound: min ratio over the |b|=floor(n/2) sector
for q in (n//2,(n+1)//2):
    mn=None
    for i in range(N):
        if pc[i]!=q: continue
        g=Fraction(TV[i],Vi[i])
        if mn is None or g<mn: mn=g
    lo=int((float(mn)**(1/n))*1e10)/1e10
    # exact: largest 10-decimal L with L^n <= mn
    L=Fraction(int(float(mn)**(1/n)*1e10)+2,10**10)
    while L**n>mn: L-=Fraction(1,10**10)
    print("sector",q,"min ratio",float(mn)," => rho^(1/n) >=",float(L), "exact check", L**n<=mn)
print("TV(0)/V(0) = T(0,0) =", Fraction(TV[0],Vi[0]))
