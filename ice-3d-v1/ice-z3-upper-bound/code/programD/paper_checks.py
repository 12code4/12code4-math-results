"""Referee checks of numbers quoted in paper/main.tex (independent of the lab's programs)."""
from fractions import Fraction
from decimal import Decimal, getcontext
import numpy as np, itertools
getcontext().prec=50
def smallestD(R,n):
    x=Decimal(R.numerator)/Decimal(R.denominator); j=int(x**(Decimal(1)/n)*10**10)-2
    while Fraction(j,10**10)**n<R: j+=1
    while Fraction(j-1,10**10)**n>=R: j-=1
    return f"{j//10**10}.{j%10**10:010d}"
rows=[(2,2,8572836160859459,47,"2.7936930148"),(2,4,5280584131889159,41,"2.6457969899"),
      (2,6,7238781333819259,36,"2.6214935963"),(2,8,1268989202061171,28,"2.6131457171"),
      (4,4,870976144533051,28,"2.5523950803")]
for m,k,num,e,Dp in rows:
    R=Fraction(num,2**e); D=smallestD(R,m*k)
    print(f"{m}x{k}: value {Decimal(num)/Decimal(2**e):.12f}  smallest D = {D}  paper {Dp}  {'OK' if D==Dp else 'DIFF'}")
# exact certificate of check3 (quoted in paper) and the float table value for 4x4
c3=Fraction(17843550252718492965977,5499394649109770)
print("check3 cert", Decimal(c3.numerator)/Decimal(c3.denominator), "D:",smallestD(c3,16),
      " table value >= check3 cert?", Fraction(870976144533051,2**28)>=c3)
# square-ice control (Remark 1): T(a,b)=#orientations of the k-cycle with in-degree 1-a_i+b_i
def cyc_count(c):
    k=len(c); n=0
    for x0 in (0,1):
        x=[x0]; ok=True
        for i in range(1,k+1):
            xi=x[-1]+1-c[i%k]  # indeg(i)=x_{i-1}+1-x_i
            if xi not in (0,1): ok=False;break
            x.append(xi)
        if ok and x[k]==x0: n+=1
    return n
for k in (2,4,6,8,10):
    S=list(itertools.product((0,1),repeat=k)); idx={s:i for i,s in enumerate(S)}
    T=np.zeros((len(S),len(S)))
    for a in S:
        for b in S:
            c=[1-a[i]+b[i] for i in range(k)]
            if min(c)>=0 and max(c)<=2: T[idx[a],idx[b]]=cyc_count(c)
    assert np.allclose(T,T.T)
    rho=max(abs(np.linalg.eigvalsh(T)))
    print(f"square ice k={k}: rho^(1/k) = {rho**(1/k):.4f}")
print("Lieb (4/3)^(3/2) =", (4/3)**1.5)
print("rel gaps: 3D", (2.5524-2.5224)/2.5224, " 2D width4", (1.5888-(4/3)**1.5)/(4/3)**1.5)
