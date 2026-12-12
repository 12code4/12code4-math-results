# hall12: driver. mode 'cheap': all non-m3 conditions of side9 for n in [lo,hi]; mode 'm3': the m>=3, l>=2 part.
import sys
from fractions import Fraction as F
import side9 as S
mode,K,lo,hi=sys.argv[1],F(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4])
first=None; last=None; lastparts=None
for n in range(lo,hi+1):
    if mode=='cheap':
        c,_,_,_=S.parts_cheap(n,K); ok=all(c.values())
    else:
        ok=S.m3ok(n,K)
    if ok and first is None: first=n
    if not ok: last=n; first=None; lastparts=(S.parts_cheap(n,K)[0] if mode=='cheap' else None)
print(mode,"K",K,"range",lo,hi,"all ok from",first,"last fail",last,
      ([x for x,v in lastparts.items() if not v] if lastparts else ''),flush=True)
