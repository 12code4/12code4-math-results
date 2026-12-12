# Triple Lemma check: all triples of integers in (tau,2n), tau=C*n/2. Exact rationals.
# non-chain: E=sum 1/v - sum 1/lcm ; chain {v,2v,w}: E=1/v+1/w-1/lcm(v,w). Claim 2n*E > 5/2 when C>=16/10.
# Also exact union sizes on windows X=0,-1,-M/2,random for M=ceil(C n^2): union >= 2n when M>=1.6n^2+4n.
import sys, math, random
from fractions import Fraction as F
from itertools import combinations
rnd=random.Random(2); tot=0; worst=None; utests=0; ubad=0; umin=None
for C in (F(8,5),F(7,4),F(19,10)):
    for n in list(range(6,41,2))+[50,64]:
        M=math.ceil(C*n*n); lo=M//(2*n)+1; vals=list(range(lo,2*n))
        for t in combinations(vals,3):
            a,b,c=t; tot+=1
            if b==2*a: E=F(1,a)+F(1,c)-F(1,math.lcm(a,c))
            elif c==2*a: E=F(1,a)+F(1,b)-F(1,math.lcm(a,b))
            elif c==2*b: E=F(1,b)+F(1,a)-F(1,math.lcm(a,b))
            else: E=F(1,a)+F(1,b)+F(1,c)-F(1,math.lcm(a,b))-F(1,math.lcm(a,c))-F(1,math.lcm(b,c))
            x=2*n*E
            if worst is None or x<worst[0]: worst=(x,n,t,str(C))
            assert x>F(5,2),(n,t)
            if M>=F(8,5)*n*n+4*n and n<=24 and rnd.random()<0.2:
                L=math.lcm(a,b,c)
                for X in (0,-1,-(M//2),L-M,L-1-M//2,rnd.randrange(L)):
                    u=len(set(m for v in t for m in range((X//v+1)*v,X+M+1,v))); utests+=1
                    if u<2*n: ubad+=1; print("UNION<2n",n,M,t,X,u)
                    if umin is None or u-2*n<umin[0]: umin=(u-2*n,n,M,t,X)
print("triples",tot,"min 2n*E =",float(worst[0]),worst[1:],"| exact-union tests",utests,"below 2n:",ubad,"min union-2n",umin)
