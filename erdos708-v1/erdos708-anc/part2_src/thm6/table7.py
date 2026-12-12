# n0(C) for Theorem 6 (hall8) = Theorem 5 with Prop V' replaced by "Prop V' or Prop V''".
# Reuses table6.py's X'''' and XV' slack functions unchanged (imported from the lab repo); only the side condition changes.
# Float bisection on the T grid, then Decimal (60 digits) recheck of n0 (strict, no margin), n0-1 fails on the full grid
# in Decimal, and spot monotonicity for the same T's.
import sys
sys.path.insert(0,'../thm5')
import table6 as t6
from decimal import Decimal as D
def sideV1(C,n):   # Prop V' (Theorem 5)
    return n>=8 and 3*C>=4 and 21*C*n*n>=32*n*n+80*n and 2*C*n*n>=(n+5)*(2*n-1) and C*n*n>(n+1)**2
def sideV2(C,n):   # Prop V'' (hall8), M = C n^2
    M=C*n*n
    return (n>=8 and 3*M>=4*n*n and 3125*M>=4096*n*n and 21*M>=16*n*n+2000*n and 7*M>=5*n*n+1095*n
            and 3*M>=4*n*n+28*n and 2*M>=(n+5)*(2*n-1) and M>(n+1)**2)
MODE=sys.argv[2] if len(sys.argv)>2 else 'either'
def side(C,n):
    if MODE=='V2only': return sideV2(C,n)
    return sideV1(C,n) or sideV2(C,n)
t6.side=side
if __name__=="__main__":
    for Cs_ in sys.argv[1].split(','):
        Cd=D(Cs_); Cf=float(Cs_)
        n0=t6.n0float(Cf,Cd)
        T1=t6.findT(t6.slack_X4,Cf,n0,t6.FL,1e-9); T=t6.findT(t6.slack_XV,Cf,n0,t6.FL,1e-9)
        i1=round(T1*4000/Cf); i2=round(T*4000/Cf); T1d=Cd*i1/4000; Td=Cd*i2/4000
        s1=t6.slack_X4(Cd,T1d,n0,t6.DC); s2=t6.slack_XV(Cd,Td,n0,t6.DC)
        fails=not t6.okdec_full(Cd,n0-1)
        spots=(n0+1,n0+2,n0+7,2*n0,3*n0+1,10*n0,97*n0+3)
        mono=all(side(Cd,m) and t6.slack_X4(Cd,T1d,m,t6.DC)>0 and t6.slack_XV(Cd,Td,m,t6.DC)>0 for m in spots)
        which='V1' if sideV1(Cd,n0) else 'V2'
        print(f"C {Cs_} n0 {n0} via {which} (V2 ok at n0: {sideV2(Cd,n0)})  T1={float(T1d):.5f} (X4 slack {float(s1):.3e})  T={float(Td):.5f} (XV slack {float(s2):.3e})  dec-pass:{s1>0 and s2>0 and side(Cd,n0)}  n0-1 fails (Decimal, full grid): {fails}  spot-monotone: {mono}",flush=True)
