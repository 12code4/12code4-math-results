# Real-data check of the NEW inequalities of Prop XV' and Prop X'''' (hall7).
# Data generation as in thm4/xv.py (real GS(M;2n-2) sets, 1.6n^2 <= M < 2n^2+n), plus wider k and more families.
# Exact rationals (Fraction) for every bound; overlaps counted exactly.
import sys, math, random
from fractions import Fraction as F
R='..'
sys.path.insert(0,R); sys.path.insert(0,R+'/thm3')
from gscore import gs_list, is_gs, primes_upto, factor, divisors
from real2k import mult
rnd=random.Random(7)
ns=[int(x) for x in sys.argv[1].split(',')] if len(sys.argv)>1 else [12,16,20,26,32,40]
cnt_t={'pairmassV':0,'gcdmassV':0,'case1V':0,'cs':0,'pv':0,'pij':0,'Xpair':0,'Xgcd':0,'concl':0,'yv':0}
bad={k:0 for k in cnt_t}; worst={}
def upd(key,ratio):
    if key not in worst or ratio>worst[key]: worst[key]=ratio
def phi(t): return t-1 if t>=2 else t*t/4
nv=0
for n in ns:
    r=2*n-2; ps=primes_upto(r)
    CLO=float(sys.argv[2]) if len(sys.argv)>2 else 1.6
    Ms=[M for M in range(math.ceil(CLO*n*n),2*n*n+n) if is_gs(M,M,r,ps)]
    for M in sorted(set(Ms[(len(Ms)-1)*i//7] for i in range(8))):
        G=gs_list(M,r); cnt={}; big={}
        for a in G:
            b=min(d for d in divisors(factor(a,ps)) if 2*n*d>M); c=a//b
            if b>=2*n: big[b]=b//min(factor(b,ps))
            else:
                for x in set((b,c)):
                    if 2*n*x>M and x*n>M: cnt[x]=cnt.get(x,0)+1
        Cn=F(M,n*n)
        for v in sorted(cnt,key=lambda v:-cnt[v])[:8]:
            nv+=1
            ks=sorted(set([M//v+1,(M//v+1+n)//2,n]+[rnd.randint(M//v+1,n) for _ in range(3)]))
            for k in ks:
                if k>n or v*k<=M: continue
                pool=[b for b in big if b*k>M]
                if not pool: continue
                fams=[pool if len(pool)<=40 else rnd.sample(pool,40)]
                fams+=[rnd.sample(pool,min(len(pool),rnd.randint(1,10))) for _ in range(8)]
                fams.append(sorted(pool,key=lambda b:-math.gcd(b,v)*M//b)[:6])
                fams.append(sorted(pool)[:5]); fams.append(sorted(pool)[:12])
                for fam in fams:
                    rr=len(fam); s={b:big[b] for b in fam}; y={b:F(M,b) for b in fam}; yv=F(M,v)
                    Y=sum(y.values()); W=Y+yv; Ss=sum(s.values())
                    mu=F(M,k**3)
                    # yv > M/(2n) and (k/M) yv^2 >= k*M/(4n^2)
                    cnt_t['yv']+=1
                    if not (yv>F(M,2*n) and F(k,M)*yv*yv>=F(k*M,4*n*n) and yv<k): bad['yv']+=1
                    # gcd mass (pure arithmetic)
                    gm=sum(F(math.gcd(fam[i],fam[j]))*y[fam[i]]*y[fam[j]]/M for i in range(rr) for j in range(i))+sum(F(math.gcd(b,v))*y[b]*yv/M for b in fam)
                    bnd=F(k,2*M)*max(W,k)*Ss; cnt_t['gcdmassV']+=1
                    if gm>bnd: bad['gcdmassV']+=1
                    upd('gcdmassV',float(gm/bnd))
                    # X'''' gcd mass without v
                    gx=sum(F(math.gcd(fam[i],fam[j]))*y[fam[i]]*y[fam[j]]/M for i in range(rr) for j in range(i))
                    bx=F(k*k,2*M)*F(phi(Y/k))*Ss if Y>0 else 0; cnt_t['Xgcd']+=1
                    if gx>bx: bad['Xgcd']+=1
                    if bx>0: upd('Xgcd',float(gx/bx))
                    # per-pair bounds for case 1
                    L=v
                    for b in fam[:6]: L=math.lcm(L,b)
                    for X in (0,-1,L-1-M//2,L-M,rnd.randrange(10**9),v*rnd.randrange(10**6)):
                        Sv=set(mult(v,X,M)); Sb={b:set(mult(b,X,M)) for b in fam}
                        ov={b:len(Sv&Sb[b]) for b in fam}
                        oij=[(fam[i],fam[j],len(Sb[fam[i]]&Sb[fam[j]])) for i in range(rr) for j in range(i)]
                        pm=sum(ov.values())+sum(o for _,_,o in oij)
                        cnt_t['pairmassV']+=1
                        if pm>F(rr*(rr+1),2)+bnd: bad['pairmassV']+=1
                        pmx=sum(o for _,_,o in oij); cnt_t['Xpair']+=1
                        if pmx>F(rr*(rr-1),2)+bx: bad['Xpair']+=1
                        # case-1 pair bounds: (i,v): |S_i^S_v| <= y_i y_v (k/M)(1+eps_v), eps_v = max((2/C)mu, (1+2/C)sqrt(mu)-1), C=M/n^2 here
                        C=Cn; smu=math.sqrt(float(mu))*(1+1e-12)
                        epsv=max(float(2/C*mu),(1+2/float(C))*smu-1); epsij=max(smu,float(mu))
                        for b in fam:
                            cnt_t['pv']+=1
                            if ov[b]>float(y[b]*yv*F(k,M))*(1+epsv)+1e-9: bad['pv']+=1
                        for bi,bj,o in oij:
                            cnt_t['pij']+=1
                            if o>float(y[bi]*y[bj]*F(k,M))*(1+epsij)+1e-9: bad['pij']+=1
                        # Cauchy-Schwarz chain: sum d^2 <= Lam* + (k/M)(1+epshat)(W^2 - yv^2)
                        Lv=len(Sv); Lam=Lv+sum(len(Sb[b]) for b in fam)
                        sd2=Lam+2*pm; eh=max(epsv,epsij)
                        cnt_t['case1V']+=1
                        if sd2>Lam+float(F(k,M)*(W*W-yv*yv))*(1+eh)+1e-9: bad['case1V']+=1
                        U=set(Sv)
                        for b in fam: U|=Sb[b]
                        cnt_t['cs']+=1
                        if len(U)*sd2<Lam*Lam: bad['cs']+=1
                        rhs=min(k,Lv+sum(len(Sb[b])-s[b]+1 for b in fam)); cnt_t['concl']+=1
                        if len(U)<rhs: bad['concl']+=1
print("n",ns,"small values v",nv)
for key in cnt_t: print(f"{key:10s} tests {cnt_t[key]:7d} failures {bad[key]}"+(f"  max ratio lhs/bound {worst[key]:.4f}" if key in worst else ""))
