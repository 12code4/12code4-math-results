import sys; sys.path.insert(0,'..'); sys.path.insert(0,'../shared')
import sys, random
from padv import search
from hall import match
from hall3 import pieces, wins
from gscore import primes_upto
n=int(sys.argv[1]); rnd=random.Random(int(sys.argv[3])); ps=primes_upto(2*n-2)
for M in map(int,sys.argv[2].split(',')):
    s,A=search(n,M,800,rnd)
    pc=pieces(A,M,n)
    mm=min(match(pc,x,M) for x in wins(pc,M,rnd,ps,300))
    tau=M/(2*n)
    print(f"n={n} M={M} ({M/n/n:.2f}n^2) cert score {s}; Hall matched {mm}/{len(pc)} over 300 windows; big pieces {sorted(p for p in pc if p>tau)}",flush=True)
