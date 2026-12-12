# Check Lemma C (lambda_a^2 > tau for every a in GS(M;2n-2)) and the single-value bound, exact rationals.
import sys, math
from fractions import Fraction as F
sys.path.insert(0,'.')
from gsdata import *
LO=F(sys.argv[1]); HI=F(sys.argv[2]); ns=[int(x) for x in sys.argv[3].split(',')]; nM=int(sys.argv[4])
tot=0; bad=0; minratio=None; sv=0; svbad=0
for n in ns:
    for M in gs_Ms(n,LO,HI,nM):
        tau,G,elems=build(n,M)
        for a,sm,b,c in elems:
            lam=F((2*n-1)*a,M); tot+=1
            if not lam*lam>tau: bad+=1
            q=lam*lam/tau
            if minratio is None or q<minratio[0]: minratio=(q,n,M,a)
        inst={}
        for a,sm,b,c in elems:
            for x in sm: inst[x]=inst.get(x,0)+1
        for v,N in inst.items():
            sv+=1
            dem=demand([v],elems,n)[0]
            if dem>M//v: svbad+=1; print("single fail",n,M,v,dem,M//v, "M>=(2n-1)sqrt(2n)?", M*M>=(2*n-1)**2*2*n)
print("elements",tot,"lambda^2<=tau failures",bad,"min lambda^2/tau",float(minratio[0]),minratio[1:])
print("single values",sv,"demand>floor(M/v) failures",svbad)
