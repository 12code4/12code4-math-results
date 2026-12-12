# Sharpened Triple Lemma check (hall7): for three distinct integers in (tau,2n), tau=M/(2n), C=M/n^2 >= 4/3:
#  no divisibility:  2n*E  > 21/8,   E = sum 1/v - sum 1/lcm
#  pair (v,2v) + w:  2n*E' > 8/3,    E'= 1/v + 1/w - 1/lcm(v,w)
# exact rationals; also exact unions in windows vs 2n when 21M >= 32n^2+80n.
import sys, math, random
from fractions import Fraction as F
sys.path.insert(0,'../thm3')
from real2k import mult
rnd=random.Random(3)
def lcm(a,b): return a*b//math.gcd(a,b)
tot=0; mn=None; mnarg=None; bad=0; ucnt=0; ubad=0; uminex=None
for n in list(range(6,41,2))+[50,64,80]:
    for C in (F(4,3)+F(1,100),F(29,20),F(3,2),F(32,21),F(8,5),F(19,10)):
        M=math.ceil(C*n*n); tau=F(M,2*n)
        vals=[v for v in range(1,2*n) if v>tau]
        for i in range(len(vals)):
            for j in range(i+1,len(vals)):
                for l in range(j+1,len(vals)):
                    a,b,c=vals[i],vals[j],vals[l]; tot+=1
                    if b==2*a or c==2*a or c==2*b:
                        v=a if (b==2*a or c==2*a) else b
                        w=[x for x in (a,b,c) if x!=v and x!=2*v][0]
                        e=F(2*n)*(F(1,v)+F(1,w)-F(1,lcm(v,w))); lim=F(8,3)
                    else:
                        assert b%a and c%a and c%b
                        e=F(2*n)*(F(1,a)+F(1,b)+F(1,c)-F(1,lcm(a,b))-F(1,lcm(a,c))-F(1,lcm(b,c))); lim=F(21,8)
                    if e<=lim: bad+=1; print("FAIL",n,C,a,b,c,e)
                    if mn is None or e<mn: mn=e; mnarg=(n,float(C),a,b,c)
                    if n<=26 and 21*M>=32*n*n+80*n and rnd.random()<0.02:
                        L=lcm(lcm(a,b),c)
                        for X in (0,-1,L-1-M//2,rnd.randrange(10**7)):
                            U=set(mult(a,X,M))|set(mult(b,X,M))|set(mult(c,X,M)); ucnt+=1
                            if len(U)<2*n: ubad+=1; print("UNION FAIL",n,M,a,b,c,X,len(U))
                            ex=len(U)-2*n
                            if uminex is None or ex<uminex: uminex=ex
print("triples",tot,"failures",bad,"min 2nE",float(mn),"at (n,C,v1,v2,v3)",mnarg)
print("window unions (21M>=32n^2+80n, n<=26):",ucnt,"failures",ubad,"least excess over 2n",uminex)
