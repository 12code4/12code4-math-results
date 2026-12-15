# Exhaustive: every set S with max S = L, |S| <= 4, L in [6,18], every window start x < 40; ZK and pair/single peel vs exact h.
import sys, itertools; import os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from kappa import kappa
from exact_h import h, rshared
L0,L1=int(sys.argv[1]),int(sys.argv[2])
tests=viol=0
for L in range(L0,L1+1):
  for x in range(0,40):
    I=range(x+1,x+L+1); cache={}
    def H(S):
        if S not in cache: cache[S]=h(list(S),I) if S else 0
        return cache[S]
    for n in (2,3,4):
      for S in itertools.combinations(range(2,L+1),n):
        if max(S)!=L: continue
        hS=H(S)
        for a in S:
          R=tuple(b for b in S if b!=a); hr=H(R)
          tests+=2
          if hS>hr+max(1,kappa(rshared(list(S),a),hr,L,3)): viol+=1; print("ZK",S,a,x)
          kk=kappa(a,hr,L,3)
          if kk<=3 and hS>hr+kk: viol+=1; print("PEEL1",S,a,x)
        for T in itertools.combinations(S,2):
          R=tuple(b for b in S if b not in T); hr=H(R); tests+=1
          kk=kappa(T[0]*T[1],hr,L,3)
          if kk<=3 and hS>hr+kk: viol+=1; print("PEEL2",S,T,x)
print("L",L0,L1,"tests",tests,"violations",viol)
