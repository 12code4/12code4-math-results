# Targeted: exhaustive small cases to show the exact-h harness catches broken slot rules (power check).
import sys, itertools; import os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from mutate import kgen
from exact_h import h
found={'noi':None,'m1':None}
for L in range(6,19):
  for x in range(0,40):
    I=range(x+1,x+L+1)
    for n in (2,3,4):
      for S in itertools.combinations(range(2,L+1),n):
        if max(S)!=L: continue
        hS=h(list(S),I)
        for T in itertools.combinations(S,2):
          R=[b for b in S if b not in T]; hr=h(R,I) if R else 0
          for v in ('noi','m1'):
            if found[v]: continue
            kk=kgen(T[0]*T[1],hr,L,3,v)
            if kk<=3 and hS>hr+kk: found[v]=(S,T,x,L,hS,hr,kk); print(v,found[v],flush=True)
          if hr+kgen(T[0]*T[1],hr,L,3,'ok')<hS: print("REAL VIOLATION",S,T,x); sys.exit()
        if all(found.values()): print(found); sys.exit()
print(found)
