"""Erdős #708 (2026-12-02): independent max-TV scan (Sonnet agent, written from the definitions; exact MILP via HiGHS).
Usage: python3 induct_tv11_indep_sonnet.py N OUTFILE [R]  (default N = 11, R = 2N-2)."""
import sys, time
from math import gcd
N=int(sys.argv[1]) if len(sys.argv)>1 else 11; R=int(sys.argv[3]) if len(sys.argv)>3 else 2*N-2
# 2026-12-13: optional R (relay threshold r = g(N-1) bound); range r(r+1)(r+2) when R is given (Lemma GS bound)
MAXM=R*(R+1)*(R+2) if len(sys.argv)>3 else R*R*(R+2)
t0=time.time()
# factorization
spf=list(range(MAXM+1))
for i in range(2,int(MAXM**.5)+1):
    if spf[i]==i:
        for j in range(i*i,MAXM+1,i):
            if spf[j]==j: spf[j]=i
def fac(n):
    f={}
    while n>1:
        p=spf[n]; f[p]=f.get(p,0)+1; n//=p
    return f
Om=[0]*(MAXM+1)
for n in range(2,MAXM+1): Om[n]=sum(fac(n).values())
isprime=lambda n:n>=2 and Om[n]==1
def divisors(n):
    ds=[1]
    for p,e in fac(n).items():
        ds=[d*p**k for d in ds for k in range(e+1)]
    return sorted(ds)
# per d: thresholds on (A=M//(R+1), B=M//(R+2)).
# packable iff prime, Omega<=2, or
#  (a) d composite and d<=A
#  (b) exists composite q|d, d/q prime (or 1): q<=A  [q=d is case (a)]
#  (c) exists composite q1>=q2 both divisors of d, d | q1*q2, q1<=A, q2<=B
info={}
for d in range(2,MAXM+1):
    if Om[d]<=2: info[d]=None; continue   # always packable
    ds=[x for x in divisors(d) if Om[x]>=2]
    a=min([q for q in ds if d%q==0 and (d//q==1 or Om[d//q]==1)])  # (a)+(b) combined, min composite q
    pairs=[]
    for i,x in enumerate(ds):
        for y in ds[i:]:
            if (x*y)%d==0:
                pairs.append((y,x))  # (larger, smaller)
    # pareto
    pairs=sorted(set(pairs)); par=[]; best=10**9
    for q1,q2 in pairs:
        if q2<best: par.append((q1,q2)); best=q2
    info[d]=(a,par)
def GS(M):
    A=M//(R+1); B=M//(R+2); out=[]
    for d in range(2,M+1):
        v=info[d]
        if v is None: continue
        a,par=v
        if a<=A: continue
        if any(q1<=A and q2<=B for q1,q2 in par): continue
        out.append(d)
    return out
feas={}
for M in range(8,MAXM+1):
    g=GS(M)
    if g and g[-1]==M and len(g)>=N: feas[M]=g
print("feasible",len(feas),flush=True)
# TV
primes=[p for p in range(2,MAXM+1) if spf[p]==p]
def mfunc(p,M,emax):
    # valuations of t=1..M, descending
    vals=[]
    pk=p; j=1
    cnt=[M]  # cnt[j]=#t with v>=j
    while pk<=M:
        cnt.append(M//pk); pk*=p
    # build sorted desc list of v_p(t) for t with v>=1
    vs=[]
    for j in range(len(cnt)-1,0,-1):
        n=cnt[j]-(cnt[j+1] if j+1<len(cnt) else 0)
        vs+= [j]*n
    res=[0]*(emax+1)
    for e in range(1,emax+1):
        s=0;m=0
        for v in vs:
            s+=min(v,e); m+=1
            if s>=e: break
        res[e]=m
        # vs finite; e<=sum always? assume ok
        assert s>=e,(p,M,e)
    return res
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix
def solve(M,g):
    # exact MILP: x_d binary (10 of GS\{M}); y_{p,m}=1 allowed only if e_p >= T_{p,m}; maximize sum y
    others=[d for d in g if d!=M]
    ps=sorted({p for d in g for p in fac(d)})
    base=[fac(M).get(p,0) for p in ps]
    V=[[fac(d).get(p,0) for d in others] for p in ps]
    n=len(others)
    rows=[]  # (T, pi)
    for pi,p in enumerate(ps):
        emax=base[pi]+sum(sorted(V[pi],reverse=True)[:N-1])
        if emax==0: continue
        mf=mfunc(p,M,emax)
        for m in range(1,max(mf)+1):
            T=min(e for e in range(emax+1) if mf[e]>=m)
            rows.append((T,pi))
    ny=len(rows); nv=n+ny
    A=lil_matrix((ny+1,nv)); lb=np.full(ny+1,-np.inf); ub=np.zeros(ny+1)
    for r,(T,pi) in enumerate(rows):
        for k in range(n):
            if V[pi][k]: A[r,k]=-V[pi][k]
        A[r,n+r]=T; ub[r]=base[pi]
    for k in range(n): A[ny,k]=1
    lb[ny]=N-1; ub[ny]=N-1
    c=np.zeros(nv); c[n:]=-1
    res=milp(c,constraints=LinearConstraint(A.tocsr(),lb,ub),integrality=np.ones(nv),bounds=Bounds(0,1),options={"mip_rel_gap":0})
    assert res.status==0,(M,res.message)
    x=[others[k] for k in range(n) if res.x[k]>0.5]
    # recompute TV directly from chosen set
    Aset=x+[M]
    tv=0
    for p in ps:
        e=sum(fac(a).get(p,0) for a in Aset)
        if e: tv+=mfunc(p,M,e)[e]
    assert abs(tv+res.fun)<1e-6,(M,tv,res.fun)
    return tv,sorted(Aset)
out=[]
out.append("Feasible M count=%d min=%s max=%s"%(len(feas),min(feas) if feas else None,max(feas) if feas else None))
out.append("Feasible M list: "+str(sorted(feas)))
overall=0
for M in sorted(feas):
    g=feas[M]
    best,arg=solve(M,g)
    overall=max(overall,best)
    line="M=%d |GS|=%d maxTV=%d witness %s"%(M,len(g),best,arg)
    out.append(line); print(line,"t=%.0f"%(time.time()-t0),flush=True)
out.append("overall max TV=%d  <=%d: %s"%(overall,2*N,overall<=2*N))
out.append("runtime %.1fs"%(time.time()-t0))
open(sys.argv[2] if len(sys.argv)>2 else "result.txt","w").write("\n".join(out)+"\n")
print("\n".join(out[:2]),out[-2:])
