from laws import *
from fractions import Fraction as F
import math
Q="/home/user/math-lab/problems/percolation/results/archimedean_bond_2026_12/"
def parse(path):
    L=[l.split() for l in open(path) if not l.startswith('#')]
    i=0; units=[]; hdr={}
    while i<len(L):
        t=L[i]
        if t[0] in('KIND','K','B','U'): hdr[t[0]]=t[1:]; i+=1
        elif t[0]=='T':
            n=int(L[i+1][1]); rows=L[i+2:i+2+n]; units.append((t[2:],rows)); i+=2+n
        else: raise SystemExit(t)
    return hdr,units
for fin,qf,pstr in [("R3lo_cert.in","R3lo_cert.q","0.5044672"),("R3up_cert.in","R3up_cert.q","0.5418416")]:
    hdr,units=parse(Q+fin)
    p=F(pstr); q=read_q(Q+qf); d=1
    for x in q: d=d*x.denominator//math.gcd(d,x.denominator)
    qn=[int(x*d) for x in q]
    worst=0; mism=0
    for z,(T,rows) in zip(REGION,units):
        # author terminal order for unit z
        order=[]
        for U in [(z[0],z[1]),(z[0]-1,z[1]),(z[0],z[1]-1)]:
            cs=sorted([v for v in lab if lab[v][0]==("A",U) and z in D_corners(*lab[v][1])], key=lambda v: lab[v][1])
            order+=cs
        Acs,lawP,denP=lattice_unit_law(z,p)
        Acs2,lawQ=ref_unit_law(z,qn)
        def reord(law,Acs):
            pos={v:i for i,v in enumerate(Acs)}
            out={}
            for k,w in law.items():
                m={}; key=tuple(m.setdefault(k[pos[v]],len(m)) for v in order)
                out[key]=out.get(key,0)+w
            return out
        P=reord(lawP,Acs); Qd=reord(lawQ,Acs2)
        keys=set(P)|set(Qd)
        assert len(keys)==len(rows),(len(keys),len(rows))
        for r in rows:
            k=tuple(map(int,r[:6])); a=F(r[6]) if r[6]!='0' else F(0); b=F(r[7]) if r[7]!='0' else F(0)
            ep=F(P.get(k,0),denP); eq=F(Qd.get(k,0),d**3)
            for ex,ap in ((ep,a),(eq,b)):
                if not (ap<=ex and (ex==0 and ap==0 or ex>0 and (ex-ap)/ex<F(1,10**39))): mism+=1
                if ex>0: worst=max(worst,float((ex-ap)/ex))
    print(fin, "header", hdr['KIND'], hdr['K'], "mismatches", mism, "worst rel. rounding", worst)
