# does one unit (n=4) with r1=r2=r, y=0 reproduce Wierman 2002's 0.6281 / 0.7201 ?  floats, brute force up-sets of NC(4)
from gadgets import *
import math
def ncs(n):
    out=[]
    def rec(pos,lab,nl,st):
        if pos==n: out.append(tuple(lab)); return
        rec(pos+1,lab+[nl],nl+1,st+[nl])
        for d in range(len(st)-1,-1,-1): rec(pos+1,lab+[st[d]],nl,st[:d+1])
    rec(0,[],0,[]); return out
E=ncs(4)
def leq(a,b): return all((a[i]==a[j])<=(b[i]==b[j]) for i in range(4) for j in range(4))
U=[]
for m in range(1,1<<len(E)):
    S={E[i] for i in range(len(E)) if m>>i&1}
    if all(y in S for x in S for y in E if leq(x,y)): U.append(S)
def lawf(par,lat):
    if lat: L=unit488_lattice(Fr(par).limit_denominator(10**9))
    else: L=unit488_ref(*[Fr(x).limit_denominator(10**12) for x in par])
    return {k:float(v) for k,v in L.items()}
def mindiff(P,Q): return min(sum(Q.get(x,0)-P.get(x,0) for x in S) for S in U)
def ok_lower(p,b):
    r=math.sqrt(1/(2*b))*(1-1e-12)
    if r>1: return False
    return mindiff(lawf(p,True),lawf((r,r,b,0),False))>=0
def ok_upper(p,b):
    r=math.sqrt(1/(2*b))*(1+1e-12)
    if r>1: return False
    return mindiff(lawf((r,r,b,0),False),lawf(p,True))>=0
def best(okf,lower):
    lo,hi=(0.55,0.75)
    res={}
    for mode in ('b=p','b free'):
        a,c=0.55,0.80
        for _ in range(30):
            mid=(a+c)/2
            if mode=='b=p': good=okf(mid,mid)
            else: good=any(okf(mid,bb/200) for bb in range(100,201))
            if good==lower: a=mid
            else: c=mid
        res[mode]=(a+c)/2
    return res
print('lower (max p with lattice <=st subcritical star):',best(ok_lower,True))
print('upper (min p with lattice >=st supercritical star):',best(ok_upper,False))
