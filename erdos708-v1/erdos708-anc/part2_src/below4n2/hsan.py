import sys; sys.path.insert(0,'..'); sys.path.insert(0,'../shared')
# Sanity: hybrid certificate pass => matching found on every sampled window (all pieces). own code.
import sys, random
from hyb import hscore
from padv import bigT
from hall import match
from hall3 import pieces, wins
from gscore import gs_list, primes_upto
from tri import beta
n=int(sys.argv[1]); rnd=random.Random(n); ps=primes_upto(2*n-2)
tot=passed=contra=hallfail=0
for M in range(2*n,4*n*n):
    G=gs_list(M,2*n-2)
    if M not in G or len(G)<n: continue
    P={a:(beta(a,M,n),a//beta(a,M,n)) for a in G}; others=[a for a in G if a!=M]
    for _ in range(6):
        A=[M]+rnd.sample(others,n-1); tot+=1
        ok=hscore(M,bigT(A,M,n,P))>=0; passed+=ok
        pc=pieces(A,M,n); mm=min(match(pc,x,M) for x in wins(pc,M,rnd,ps,40))
        if mm<len(pc): hallfail+=1
        if ok and mm<len(pc): contra+=1; print("CONTRADICTION",M,A,flush=True)
print(f"n={n}: sets {tot}, hybrid pass {passed}, Hall failures on sampled windows {hallfail}, contradictions {contra}")
