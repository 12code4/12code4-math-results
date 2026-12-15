# Independent evaluator of win(c,b) of Lemma 5.6, written from the paper's definition only.
# Sound by construction: it may fail to find a win (UNKNOWN) but never reports a false win,
# because it uses a weaker infeasibility test (gcds of up to 4 entries) and explores moves
# existentially / adversary choices universally.
import sys, itertools
from math import gcd
from functools import lru_cache
sys.setrecursionlimit(10000)
def factor(n):
    f={}; p=2
    while p*p<=n:
        while n%p==0: f[p]=f.get(p,0)+1; n//=p
        p+=1
    if n>1: f[n]=f.get(n,0)+1
    return f
def lcm(a,b): return a//gcd(a,b)*b
def solve(S, T, budget=2_000_000):
    M=max(S); E={}
    for a in S:
        for p,e in factor(a).items(): E[p]=E.get(p,0)+e
    primes=sorted(E)
    nodes=[0]
    def v(x,p):
        k=0
        while x%p==0: x//=p; k+=1
        return k
    def R(c):
        r={}
        for p in primes:
            s=sum(v(x,p) for x in c)
            if s<E[p]: r[p]=E[p]-s
        return r
    def infeasible(c):
        m=len(c)
        for k in (2,3,4):
            if k>m: break
            for sub in itertools.combinations(c,k):
                g=0
                for x in sub: g=gcd(g,x)
                if g>=2 and k>M//g+1: return True
        return False
    def divisors_le(r):
        ds=[1]
        for p,e in r.items():
            ds=[d*p**i for d in ds for i in range(e+1)]
        return sorted([d for d in ds if 2<=d<=M], reverse=True)
    @lru_cache(maxsize=None)
    def win(c,b):
        nodes[0]+=1
        if nodes[0]>budget: raise TimeoutError
        if infeasible(c): return True
        r=R(c)
        if not r: return True
        if b<1: return False
        m=len(c)
        for d in divisors_le(r):
            K=M//d
            Wi=[i for i in range(m) if c[i]%d==0]
            if len(Wi)>=K: continue
            if not win(tuple(sorted(c+(d,))),b-1): continue
            rest=[i for i in range(m) if c[i]%d]
            need=K-len(Wi); ok=True
            if need<=len(rest):
                for U in itertools.combinations(rest,need):
                    cc=list(c)
                    for i in U: cc[i]=lcm(cc[i],d)
                    if not win(tuple(sorted(cc)),b): ok=False; break
            # if need>len(rest): branch (ii) is vacuous (no such U), counts as satisfied
            if ok: return True
        return False
    try:
        return ("OK" if win((),T) else "NO"), nodes[0]
    except TimeoutError:
        return "UNKNOWN", nodes[0]
if __name__=="__main__":
    T=int(sys.argv[1]); bud=int(sys.argv[2]) if len(sys.argv)>2 else 2_000_000
    for line in sys.stdin:
        t=line.split()
        if not t or t[0].startswith('#'): continue
        nums=[int(x) for x in t if x.isdigit()]
        S=nums[-9:]
        res,nd=solve(S,T,bud)
        print(res,nd," ".join(map(str,S)),flush=True)
