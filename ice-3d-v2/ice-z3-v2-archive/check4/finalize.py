"""Exact finalizer: reads tw's .cand files (rank w Tw), returns the exact max Tw/w
per sector as a Fraction, the overall max, and the smallest ten-decimal D with
D^(mk) >= max (exact, Fractions)."""
import sys, glob
from fractions import Fraction
from decimal import Decimal, getcontext
getcontext().prec=60
def read(fn):
    hdr=None; best=None; arg=None
    for l in open(fn):
        if l.startswith('#'): hdr=l.strip(); continue
        r,w,t=l.split(); f=Fraction(int(t),int(w))
        if best is None or f>best: best,arg=f,int(r)
    return hdr,best,arg
def smallestD(R, n):
    # smallest D = j/10^10 with D^n >= R
    x=Decimal(R.numerator)/Decimal(R.denominator)
    j=int((x**(Decimal(1)/n))*10**10)-2
    while Fraction(j,10**10)**n < R: j+=1
    while j>0 and Fraction(j-1,10**10)**n >= R: j-=1
    return j
n=int(sys.argv[1]); files=sys.argv[2:]
overall=None
for fn in files:
    hdr,b,arg=read(fn)
    print(f"{fn}: {hdr}\n   argmax rank {arg}; exact max Tw/w = {b.numerator}/{b.denominator}\n   = {Decimal(b.numerator)/Decimal(b.denominator):.25f}")
    if overall is None or b>overall[0]: overall=(b,fn)
b,fn=overall
j=smallestD(b,n)
print(f"OVERALL max = {Decimal(b.numerator)/Decimal(b.denominator):.25f} (from {fn})")
print(f"D = {j//10**10}.{j%10**10:010d}  (D^{n} >= max: {Fraction(j,10**10)**n>=b}; (D-1e-10)^{n} < max: {Fraction(j-1,10**10)**n<b})")
