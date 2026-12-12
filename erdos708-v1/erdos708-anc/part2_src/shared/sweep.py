import sys,time
from gs import *
from trip import triples
from peel import peel
n=int(sys.argv[1]); step=int(sys.argv[2]) if len(sys.argv)>2 else 1
spf=spf_sieve(4*10**6)
lo=4*n*n; hi=int(2*n**2.5)+1
t=time.time(); bad=[]; cnt=0; nonempty=0; maxcl=0
for M in range(lo,hi,step):
    T=triples(M,n,spf); cnt+=1
    if not T: continue
    nonempty+=1
    ok,x,cls=peel(M,T); maxcl=max(maxcl,len(cls))
    if not ok: bad.append((M,len(x),sum(len(cls[b]) for b in x)))
print("n",n,"M in [%d,%d) step %d"%(lo,hi,step),"tested",cnt,"nonempty",nonempty,"max classes",maxcl,"peel failures",len(bad),bad[:20],"time %.0fs"%(time.time()-t),flush=True)
