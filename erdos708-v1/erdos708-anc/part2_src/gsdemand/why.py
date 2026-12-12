import sys
from fractions import Fraction as F
sys.path.insert(0,'.')
from gsdata import *
n=int(sys.argv[1]); M=int(sys.argv[2]); vs=[int(x) for x in sys.argv[3].split(',')]
tau,G,elems=build(n,M); Gs=set(G); E={a:(sm,b,c) for a,sm,b,c in elems}
r=2*n-2; ps=primes_upto(r)
print("tau",float(tau),"x0=2M/(2n-1)",float(F(2*M,2*n-1)),"amin",float(M*(tau**0.5)/(2*n-1)))
for v in vs:
    row=[]
    for t in range(1,M//v+1):
        a=v*t
        if a not in Gs:
            f=factor(a,ps); lam=F((2*n-1)*a,M)
            why=[]
            if max(f)>r: why.append('rough')
            if sum(f.values())<3: why.append('O<3')
            if any(not (p<lam) for p in f): why.append('P>=lam')
            if any(lam<=d<=tau for d in divisors(f)): why.append('div')
            row.append(f"{t}:{'/'.join(why) or '?'}")
        else:
            sm,b,c=E[a]
            row.append(f"{t}:{'H' if v in sm else 'notpiece(b='+str(b)+')'}{'2' if sm.count(v)==2 or len(sm)==2 else ''}")
    print(v, M//v, " ".join(row))
