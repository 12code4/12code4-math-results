from gs import *
from trip import triples
spf=spf_sieve(10**6)
bad=0
for n in (16,20,30):
    for M in list(range(4*n*n,4*n*n+60,7))+[5*n*n+3,int(1.5*n**2.5)]:
        T=triples(M,n,spf)
        D={a:beta(a,M,n,spf) for a in range(2,M+1) if in_GS(a,M,2*n-2,spf)}
        D={a:b for a,b in D.items() if b*n>M}
        if D!=T: bad+=1; print("MISMATCH",n,M,len(D),len(T))
print("mismatches",bad)
