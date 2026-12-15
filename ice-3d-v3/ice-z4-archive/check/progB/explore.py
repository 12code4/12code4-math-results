# Explore candidate lattices: frontier sizes for edge-sweep orderings.
import itertools, math, sys, random
RAD = {0:2,1:3,2:4,3:5,4:4,5:3,6:2}
def reduce(p, L):
    a,b,c,d,e,f = L
    x,y,z = p
    q = z//f; x-=q*d; y-=q*e; z-=q*f
    q = y//c; x-=q*b; y-=q*c
    q = x//a; x-=q*a
    return x,y,z
def num(p,L):
    a,b,c,d,e,f=L; x,y,z=reduce(p,L); return x+a*(y+c*z)
def graph(L):
    a,b,c,d,e,f=L; n=a*c*f; E=[]
    for z in range(f):
        for y in range(c):
            for x in range(a):
                s=x+a*(y+c*z)
                for v in [(1,0,0),(0,1,0),(0,0,1)]:
                    t=num((x+v[0],y+v[1],z+v[2]),L)
                    E.append((s,t))
    return n,E
def good(L):
    for v in itertools.product(range(-2,3),repeat=3):
        if 0<sum(map(abs,v))<=2 and reduce(v,L)==(0,0,0): return False
    return True
def lattices(n):
    for a in range(1,n+1):
        if n%a: continue
        for c in range(1,n//a+1):
            if (n//a)%c: continue
            f=n//(a*c)
            for b in range(a):
                for d in range(a):
                    for e in range(c):
                        L=(a,b,c,d,e,f)
                        if good(L): yield L
def peak(n,E,order):
    r=[0]*n; lg=n*1.0; best=lg; tot=0
    for (u,v) in order:
        old=lg
        for w in (u,v):
            lg+=math.log2(RAD[r[w]+1])-math.log2(RAD[r[w]]); r[w]+=1
        best=max(best,lg); tot+=2**old+2**lg
    return best
def greedy(n,E,seed=0):
    rng=random.Random(seed)
    rem=list(E); r=[0]*n; order=[]
    while rem:
        def cost(e):
            u,v=e; c=0
            for w in (u,v):
                c+=math.log2(RAD[r[w]+1])-math.log2(RAD[r[w]])
            # prefer completing sites
            return (c, rng.random())
        e=min(rem,key=cost); rem.remove(e); order.append(e)
        for w in e: r[w]+=1
    return order
if __name__=="__main__":
    n=int(sys.argv[1])
    res=[]
    for L in lattices(n):
        nn,E=graph(L)
        best=min(peak(nn,E,greedy(nn,E,s)) for s in range(5))
        res.append((best,L))
    res.sort()
    print(len(res)); 
    for x in res[:5]+res[-3:]: print(x)
