# hall9: real-data check of the NEW Case 1 inequalities (tau-bound on gcds) for Props XV5 and X5,
# plus the structural facts they use (s <= tau for big beta, gcd(beta,v) <= s, r < Lam*omega, k <= n).
# Data as in thm5/xv2.py (real GS(M;2n-2) sets), M/n^2 in [CLO, CHI). Exact rationals except the cube root omega
# (float with 1e-12 guard, only in the r-bound test).
import sys, math, random
from fractions import Fraction as F
R='..'
sys.path.insert(0,R); sys.path.insert(0,R+'/thm3')
from gscore import gs_list, is_gs, primes_upto, factor, divisors
from real2k import mult
rnd=random.Random(11)
ns=[int(x) for x in sys.argv[1].split(',')]
CLO=F(sys.argv[2]); CHI=F(sys.argv[3]); NM=int(sys.argv[4]) if len(sys.argv)>4 else 8
keys=['y_le_tau','gcdW2V','gcdW2X','s_le_tau','g_le_s','pairsum','rbound','case1bound','case1bound_X','concl','conclX']
cnt={k:0 for k in keys}; bad={k:0 for k in keys}; worst={}
def upd(key,x):
    if key not in worst or x>worst[key]: worst[key]=x
nv=0
for n in ns:
    r2=2*n-2; ps=primes_upto(r2)
    Ms=[M for M in range(math.ceil(CLO*n*n),math.ceil(CHI*n*n)) if is_gs(M,M,r2,ps)]
    if not Ms: continue
    for M in sorted(set(Ms[(len(Ms)-1)*i//(NM-1)] for i in range(NM))):
        G=gs_list(M,r2); cntv={}; big={}; tau=F(M,2*n)
        for a in G:
            b=min(d for d in divisors(factor(a,ps)) if 2*n*d>M); c=a//b
            if b>=2*n:
                s=b//min(factor(b,ps)); big[b]=s
                cnt['s_le_tau']+=1
                if not (s<=tau and s<=c): bad['s_le_tau']+=1
            else:
                for x in set((b,c)):
                    if 2*n*x>M and x*n>M: cntv[x]=cntv.get(x,0)+1
        vs=sorted(cntv,key=lambda v:-cntv[v])[:8]+[None]
        for v in vs:
            nv+=1
            lo=(M//v+1) if v else max(1,math.isqrt(M)//2)
            ks=sorted(set([lo,(lo+n)//2,n]+[rnd.randint(lo,n) for _ in range(3)]))
            for k in ks:
                if k>n or k<1 or (v and v*k<=M): continue
                pool=[b for b in big if b*k>M]
                if not pool: continue
                fams=[pool if len(pool)<=40 else rnd.sample(pool,40)]
                fams+=[rnd.sample(pool,min(len(pool),rnd.randint(1,12))) for _ in range(8)]
                if v: fams.append(sorted(pool,key=lambda b:-math.gcd(b,v)*M//b)[:8])
                fams.append(sorted(pool)[:5]); fams.append(sorted(pool)[:15])
                # many betas sharing a common s (common-s star): largest gcds
                bys={}
                for b in pool: bys.setdefault(big[b],[]).append(b)
                fams.append(max(bys.values(),key=len)[:20])
                for fam in fams:
                    rr=len(fam); s={b:big[b] for b in fam}; y={b:F(M,b) for b in fam}
                    if v:
                        for b in fam:
                            cnt['g_le_s']+=1
                            if not (math.gcd(b,v)<=s[b] and b%v!=0): bad['g_le_s']+=1
                    sig=min(s.values())
                    # Lemma W': y_i <= tau, and gcd mass <= (1/2) Psi(Z) sum s_i, Psi(Z)=tau(Z-tau) if 2tau<=Z else Z^2/4
                    for b in fam:
                        cnt['y_le_tau']+=1
                        if not y[b]<=tau: bad['y_le_tau']+=1
                    def Psi(Z): return tau*(Z-tau) if 2*tau<=Z else Z*Z/4
                    Ss=sum(s.values()); Y=sum(y.values())
                    gx=sum(F(math.gcd(fam[i],fam[j]))*y[fam[i]]*y[fam[j]] for i in range(rr) for j in range(i))
                    bX=Psi(Y)*Ss/2; cnt['gcdW2X']+=1
                    if gx>bX: bad['gcdW2X']+=1
                    if bX>0: upd('gcdW2X',float(gx/bX))
                    if v:
                        yv=F(M,v); gv=gx+sum(F(math.gcd(b,v))*y[b]*yv for b in fam)
                        bV=Psi(Y+2*yv)*Ss/2; cnt['gcdW2V']+=1
                        if gv>bV: bad['gcdW2V']+=1
                        upd('gcdW2V',float(gv/bV))
                    L=v if v else 1
                    for b in fam[:6]: L=math.lcm(L,b)
                    for X in (0,-1,L-1-M//2,L-M,rnd.randrange(10**9),(v or 7)*rnd.randrange(10**6)):
                        sets=[set(mult(b,X,M)) for b in fam]; ys=[y[b] for b in fam]
                        if v: sets.append(set(mult(v,X,M))); ys.append(F(M,v))
                        Lam=sum(len(S) for S in sets); W=sum(ys); NS=len(sets)
                        ov=sum(len(sets[a]&sets[b]) for a in range(NS) for b in range(a))
                        # (1) pair sum: sum_{a<b} |S_a^S_b| <= #pairs + (tau/M)(W^2 - sum y^2)/2
                        bnd=F(NS*(NS-1),2)+tau/M*(W*W-sum(t*t for t in ys))/2
                        cnt['pairsum']+=1
                        if ov>bnd: bad['pairsum']+=1
                        upd('pairsum',float(F(ov)/bnd) if bnd>0 else 0)
                        # (2) r < Lam*omega, omega=((1+1/sig)/M)^(1/3); Lam = sum over beta classes only (<= Lam*)
                        LamB=sum(len(S) for S in sets[:rr])
                        om=((1+1/sig)/M)**(1/3)
                        cnt['rbound']+=1
                        if not (rr<LamB*om*(1+1e-12)): bad['rbound']+=1
                        upd('rbound',rr/(LamB*om))
                        # (3) Case-1 chain: k*sum d^2/Lam^2 <= k/Lam + k*omega^2 + k*omega/Lam + lam*(W/Lam)^2, lam = k*min(tau,k)/M
                        sd2=Lam+2*ov; lam=F(k)*min(tau,k)/M
                        lhs=F(k)*sd2/(Lam*Lam)
                        rhs=float(F(k,Lam)+lam*(W/Lam)**2)+k*om*om+k*om/Lam
                        key='case1bound' if v else 'case1bound_X'
                        cnt[key]+=1
                        if float(lhs)>rhs+1e-12: bad[key]+=1
                        upd(key,float(lhs)/rhs)
                        U=set().union(*sets)
                        if v:
                            rhs2=min(k,len(sets[-1])+sum(len(sets[i])-s[fam[i]]+1 for i in range(rr)))
                            cnt['concl']+=1
                            if len(U)<rhs2: bad['concl']+=1
                        else:
                            rhs2=min(k,sum(len(sets[i])-s[fam[i]]+1 for i in range(rr)))
                            cnt['conclX']+=1
                            if len(U)<rhs2: bad['conclX']+=1
print("n",ns,"M/n^2 in",[float(CLO),float(CHI)],"(v or None) choices",nv)
for key in keys: print(f"{key:13s} tests {cnt[key]:8d} failures {bad[key]}"+(f"  max ratio lhs/bound {worst[key]:.4f}" if key in worst else ""))
