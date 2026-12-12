# sparse continuation of thr.py: same attack on about NM values of M spread over (LO*n, n^2].  usage: thr2.py nlist LO NM
import sys, random, time
from thr import *
ns=[int(x) for x in sys.argv[1].split(',')]; LO=float(sys.argv[2]); NM=int(sys.argv[3]); rnd=random.Random(3)
for n in ns:
    t0=time.time(); r=2*n-2; ps=primes_upto(r)
    Ms=[M for M in range(int(LO*n),n*n+1) if is_gs(M,M,r,ps)]
    Ms=sorted(set(Ms[(len(Ms)-1)*i//(NM-1)] for i in range(NM))); fails=0; worst=None
    for M in Ms:
        G,info=setup(n,M); top=None
        for X in windows(M,rnd)[:5]:
            b=attack(n,M,G,info,X,[0,4,6])
            if b and (top is None or b[0]>top[0]): top=b+(X,)
        if top and top[0]>0: fails+=1; print("FAIL n",n,"M",M,top[0],flush=True)
        if top and (worst is None or top[0]>worst[0]): worst=(top[0],M)
    print("n",n,"M from",Ms[0],"to",Ms[-1],"count",len(Ms),"fails",fails,"largest deficiency (M)",worst,"time %.0fs"%(time.time()-t0),flush=True)
