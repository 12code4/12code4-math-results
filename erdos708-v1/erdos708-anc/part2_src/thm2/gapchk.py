import sys; sys.path.insert(0,'..')
# Check Lemma GS divisor gap and Lemma S(2)-(4) on every element of GS(M;2n-2), all M in [2n^2,4n^2]. own code.
import sys
from gscore import gs_list
from tri import beta
def divs(a): return [d for d in range(1,a+1) if a%d==0]
def lpf(x): return next(p for p in range(2,x+1) if x%p==0)
for n in range(int(sys.argv[1]),int(sys.argv[2])+1):
    tot=bad=0; tau=None
    for M in range(2*n*n,4*n*n+1):
        tau=M/(2*n)
        for a in gs_list(M,2*n-2):
            tot+=1; lam=(2*n-1)*a/M; D=divs(a)
            if any(lam<=d<=tau for d in D): bad+=1; print("GAP",n,M,a); continue
            b=beta(a,M,n); c=a//b
            if b>2*tau and (lpf(b)==b or c>tau): bad+=1; print("S4",n,M,a)
            if lpf(b)!=b:
                q=lpf(b); s=b//q
                if not (q<=s<=c and s<=tau): bad+=1; print("S2",n,M,a,b,c)
            if c>tau and not (tau<b<=c<2*n): bad+=1; print("S3",n,M,a)
    print(f"n={n}: elements {tot}, violations {bad}",flush=True)
