# Lemma C: W_4 <= eps(G(Gamma))^(1/n) for admissible Gamma in Z^4 of index n.
# Enumerate lower-triangular HNF bases of index n, keep admissible ones
# (no nonzero lattice vector of l1-norm <= 2), count Eulerian orientations of
# G(Gamma) with program A (D=8, a=b=0), report the smallest eps^(1/n) per n.
import itertools, subprocess, os, sys, numpy as np
from math import prod
def divs(n): return [d for d in range(1,n+1) if n%d==0]
def hnfs(n):
    for d1 in divs(n):
     for d2 in divs(n//d1):
      for d3 in divs(n//(d1*d2)):
        d4=n//(d1*d2*d3)
        # rows: (d1,0,0,0),(b,d2,0,0),(c,e,d3,0),(g,h,i,d4); off-diagonal < diagonal of its column
        for b in range(d1):
         for c in range(d1):
          for e in range(d2):
           for g in range(d1):
            for h in range(d2):
             for i in range(d3):
              yield ((d1,0,0,0),(b,d2,0,0),(c,e,d3,0),(g,h,i,d4))
def red(B,x):
    x=list(x)
    for r in (3,2,1,0):
        q=x[r]//B[r][r]
        for k in range(4): x[k]-=q*B[r][k]
    return tuple(x)
def short():
    S=set()
    for i in range(4):
        for s in (1,-1):
            v=[0]*4; v[i]=s; S.add(tuple(v)); v=[0]*4; v[i]=2*s; S.add(tuple(v))
    for i,j in itertools.combinations(range(4),2):
        for s in (1,-1):
            for t in (1,-1):
                v=[0]*4; v[i]=s; v[j]=t; S.add(tuple(v))
    return S
SH=short()
def admissible(B): return all(any(red(B,v)) for v in SH)
def graph(B):
    D=[B[k][k] for k in range(4)]
    sites=list(itertools.product(*[range(d) for d in D]))
    idx={s:i for i,s in enumerate(sites)}
    E=[]
    for s in sites:
        for k in range(4):
            t=list(s); t[k]+=1; E.append((idx[s],idx[red(B,t)]))
    return len(sites),E
def eo(n,E):
    with open('g.txt','w') as f:
        f.write(f"{n} 8 {len(E)}\n"); f.write("\n".join(f"{u} {v}" for u,v in E)+"\n")
    v=np.zeros(1<<n); v[0]=1.0; v.tofile('e0.bin')
    subprocess.run(['../ice_tm','g.txt','0','e0.bin','apply','out.bin'],check=True,capture_output=True,env=dict(os.environ,CAP=str(1<<27)))
    return np.fromfile('out.bin')[0]
if __name__=="__main__":
    for n in range(int(sys.argv[1]),int(sys.argv[2])+1):
        seen={}; 
        for B in hnfs(n):
            if not admissible(B): continue
            m,E=graph(B)
            # canonical-ish key: sorted degree multiset not enough; use the EO count itself
            c=eo(m,E); seen.setdefault(round(c),B)
        best=min(seen); 
        print(n, len(seen),"distinct counts; best eps =",best," bound",best**(1/n)," lattice",seen[best], flush=True)
