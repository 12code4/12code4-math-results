# Threshold map for the joint hard-piece SDR. For (n, M) with M in GS(M;2n-2): Lagrangian max-closure search
# (min cut, own Dinic) for a Hall violator among hard pieces (> tau) of an n-set A containing M, on several windows.
# A reported FAIL is a genuine violator (pieces P of <= n elements incl. M with all multiples inside T, |P| > |T|),
# re-checked by exact Kuhn matching.  usage: thr.py nlist [maxfactor] [seed]
import sys, random, math, time
sys.path.insert(0,'..')
sys.path.insert(0,'../thm3')
from gscore import gs_list, is_gs, primes_upto, factor, divisors
from real2k import kuhn, mult
from collections import deque
INF=10**9
class Dinic:
    def __init__(s,N): s.N=N; s.g=[[] for _ in range(N)]
    def add(s,u,v,c):
        s.g[u].append([v,c,len(s.g[v])]); s.g[v].append([u,0,len(s.g[u])-1])
    def run(s,S,T):
        g=s.g; flow=0
        while True:
            lvl=[-1]*s.N; lvl[S]=0; dq=deque([S])
            while dq:
                u=dq.popleft()
                for v,c,_ in g[u]:
                    if c>0 and lvl[v]<0: lvl[v]=lvl[u]+1; dq.append(v)
            if lvl[T]<0: s.lvl=lvl; return flow
            it=[0]*s.N
            def dfs(u,f):
                if u==T: return f
                while it[u]<len(g[u]):
                    e=g[u][it[u]]; v=e[0]
                    if e[1]>0 and lvl[v]==lvl[u]+1:
                        d=dfs(v,min(f,e[1]))
                        if d>0: e[1]-=d; g[v][e[2]][1]+=d; return d
                    it[u]+=1
                return 0
            while True:
                f=dfs(S,INF)
                if f==0: break
                flow+=f
def setup(n,M):
    r=2*n-2; ps=primes_upto(r); G=gs_list(M,r); info={}
    for a in G:
        b=min(d for d in divisors(factor(a,ps)) if 2*n*d>M); c=a//b
        info[a]=[x for x in (b,c) if 2*n*x>M]
    return G,info
def demand(n,M,info,X,Tset):
    ok={}
    def inT(v):
        if v not in ok: ok[v]=all(t in Tset for t in mult(v,X,M))
        return ok[v]
    w={a:sum(1 for x in h if inT(x)) for a,h in info.items()}
    oth=sorted((a for a in w if a!=M),key=lambda a:-w[a])[:n-1]
    A=[M]+[a for a in oth if w[a]>0]
    return sum(w[a] for a in A),A,inT
def attack(n,M,G,info,X,lams,SC=4):
    vals=sorted(set(x for h in info.values() for x in h))
    el=list(info); ne=len(el); nv=len(vals); vi={v:i for i,v in enumerate(vals)}
    best=None
    for lam in lams:
        # nodes: S, T, inst, elem, value, t
        inst=[(i,x) for i,a in enumerate(el) for x in info[a]]
        N=2+len(inst)+ne+nv+M; D=Dinic(N); S=0; Tn=1
        oI=2; oE=oI+len(inst); oV=oE+ne; oT=oV+nv
        for j,(i,x) in enumerate(inst):
            D.add(S,oI+j,SC); D.add(oI+j,oE+i,INF); D.add(oI+j,oV+vi[x],INF)
        for i,a in enumerate(el):
            if a!=M and lam>0: D.add(oE+i,Tn,lam)
        for v in vals:
            for t in mult(v,X,M): D.add(oV+vi[v],oT+t-X-1,INF)
        for t in range(M): D.add(oT+t,Tn,SC)
        D.run(S,Tn)
        Tset=set(X+1+t for t in range(M) if D.lvl[oT+t]>=0)
        if not Tset: continue
        d,A,inT=demand(n,M,info,X,Tset)
        # shrink T to what the chosen pieces need
        need=set()
        for a in A:
            for x in info[a]:
                if inT(x): need.update(mult(x,X,M))
        d2,A2,_=demand(n,M,info,X,need)
        for dd,AA,TT in ((d,A,Tset),(d2,A2,need)):
            if best is None or dd-len(TT)>best[0]: best=(dd-len(TT),AA,len(TT),dd)
    return best
def windows(M,rnd):
    return [0,-1,-(M//2)-1,-(M//3),-(M//4),-(2*M//3),-M,-rnd.randrange(1,M)]
if __name__=='__main__':
    ns=[int(x) for x in sys.argv[1].split(',')]; mf=float(sys.argv[2]) if len(sys.argv)>2 else 3.0
    rnd=random.Random(int(sys.argv[3]) if len(sys.argv)>3 else 1)
    for n in ns:
        t0=time.time(); r=2*n-2; ps=primes_upto(r); last=None; fails=[]; tested=0; M=2*n; bestgap={}
        while True:
            M+=1
            lim=max(8*n,int(mf*(last or 0))+2*n)
            if M>lim: break
            if not is_gs(M,M,r,ps): continue
            G,info=setup(n,M)
            if len(G)<2: continue
            tested+=1; top=None
            for X in windows(M,rnd):
                b=attack(n,M,G,info,X,[0,2,4,5,6])
                if b and (top is None or b[0]>top[0]): top=b+(X,)
            if top and top[0]>0:
                A=top[1]; pcs=[x for a in A for x in info[a]]
                m=kuhn([mult(x,top[4],M) for x in pcs]); assert m<len(pcs)
                last=M; fails.append(M)
                print("FAIL n",n,"M",M,"M/n %.2f"%(M/n),"M/n^1.5 %.3f"%(M/n**1.5),"def",top[0],"|A|",len(A),"X",top[4],"kuhn",m,"of",len(pcs),flush=True)
            bestgap[M]=top[0] if top else None
        tail=[(M,bestgap[M]) for M in sorted(bestgap) if last is None or M>last][:12]
        print("SUMMARY n",n,"largest failing M",last,"M/n",None if not last else round(last/n,2),"#fail",len(fails),"tested",tested,"scanned to",lim,"best deficiency just above:",tail,"time %.0fs"%(time.time()-t0),flush=True)
