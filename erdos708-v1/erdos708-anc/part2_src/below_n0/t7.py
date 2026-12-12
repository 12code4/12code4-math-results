# demand slack for |V|<=2 using the superset G+ (prefilter only, no divisor-pair test of is_gs): conservative demands
import numpy as np, time, gsfast, gscore
def gplus(n, M):
    r=2*n-2; gsfast.tables(M); lo=M//(r+1)+1
    d=np.arange(lo,M+1,dtype=np.int64); L=gsfast.LPF[lo:M+1]; O=gsfast.OM[lo:M+1]
    return [int(x) for x in d[(L<=r)&(O>=3)&((M//(d//np.maximum(L,1)))<r+1)]]
for n,M in [(200,32000),(400,144000),(1000,800000)]:
    t=time.time(); r=2*n-2; ps=gscore.primes_upto(r)
    Gp=gplus(n,M); G=gsfast.gs(n,M)
    d1={}; e2=set(); nb=0
    for a in Gp:
        b,c=gsfast.pieces(n,M,a,ps)
        if b>=2*n: nb+=1; continue
        h=[x for x in (b,c) if 2*n*x>M]
        for x in h: d1[x]=d1.get(x,0)+1
        if len(h)==2: e2.add((min(h),max(h)))
    sv=np.array(sorted(v for v in d1 if M//v<=2*n-1)); Lv=M//sv; D1=np.array([d1[int(v)] for v in sv])
    g=np.gcd.outer(sv,sv); U0=Lv[:,None]+Lv[None,:]-(-(-M//(np.outer(sv,sv)//g)))
    iu=np.triu_indices(len(sv),1)
    sl2=(U0-np.minimum(D1[:,None]+D1[None,:],n+3))[iu]; sl1=Lv-np.minimum(D1,n+1)
    print(n,M,'|G+|',len(Gp),'|G|',len(G),'big elts',nb,'min slack pairs',int(sl2.min()),'singles',int(sl1.min()),'neg pairs',int((sl2<0).sum()),'max d1/L %.3f'%(D1/Lv).max(),'%.1fs'%(time.time()-t))
