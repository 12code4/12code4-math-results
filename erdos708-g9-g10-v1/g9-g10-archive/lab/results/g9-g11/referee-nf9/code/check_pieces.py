# Check the explicit W' packings in NF3 and SM9 at (u,k)=(9,3), L=M, by the definition, over every pair at each M given.
import sys
from nt import factor, isprime
def valid(pieces,G,u,L,k):
    prod=1
    for q in pieces: prod*=q
    if prod%G or len(pieces)>k: return False
    qs=sorted((q for q in pieces if q>1 and not isprime(q)),reverse=True)
    return all(L//q>=u+i+1 for i,q in enumerate(qs))
tot3=totS=0; bad=[]
Ms=[int(a) for a in sys.argv[1:]]
for M in Ms:
    C=[x for x in range(M//10+1,M+1) if not isprime(x)]
    F={x:factor(x) for x in C}
    P={x:max(F[x]) for x in C}; m={x:x//P[x] for x in C}
    small=[x for x in C if 10*m[x]*m[x]<=M*M]  # prune: need m(x)*m(y)<=M/10, m(y)>=1
    for i,x in enumerate(C):
        for y in C[i+1:]:
            if 10*m[x]*m[y]<=M:
                tot3+=1
                if not valid([P[x],P[y],m[x]*m[y]],x*y,9,M,3): bad.append(('NF3',M,x,y))
    flag={x:[a for a in F[x] if 12*x<=a*M and 10*a*a<=M] for x in C}
    fl=[x for x in C if flag[x]]
    for x in fl:
        for z in fl:
            if z==x: continue
            for a in flag[x]:
                for c in flag[z]:
                    totS+=1
                    if not valid([x//a,z//c,a*c],x*z,9,M,3): bad.append(('SM9',M,x,z,a,c))
print("NF3 pairs",tot3,"SM9 pairs",totS,"bad",len(bad),bad[:5])
