import sys, itertools
sys.path.insert(0, '.')
import recency_check as rc
from recency_check import DELTA, push, recency, TURN, STRAIGHT, J1, contexts

def sa(steps):
    p=(0,0,0); seen={p}
    for d in steps:
        p=tuple(a+b for a,b in zip(p,DELTA[d]))
        if p in seen: return False
        seen.add(p)
    return True

# 1. contexts() == set of true contexts of SA histories = prefix + stored t_1..t_j
PMAX=5
bad=0; n=0
for j in range(1,5):
    for st in itertools.product(range(6), repeat=j):
        if not sa(st): continue
        base=recency(st)
        mode = J1 if j==1 else (TURN if st[-2]>>1 != st[-1]>>1 else STRAIGHT)
        true=set()
        for pl in range(0,PMAX+1):
            for pre in itertools.product(range(6), repeat=pl):
                h=pre+st
                if not sa(h): continue
                fl = TURN if (len(h)>=2 and h[-2]>>1 != h[-1]>>1) else STRAIGHT
                true.add((recency(h), fl))
        n+=1
        if true != set(contexts(base, mode)):
            bad+=1; print("MISMATCH", st, sorted(true ^ set(contexts(base,mode))))
print("context check: stored prefixes", n, "mismatches", bad)

# 2. Entry 24 two-step rule implemented directly (notes section 3) vs framework version
def rank24(ap, a, x):
    if ap is not None and ap>>1 != a>>1:
        if x==a: return 3
        if x==ap: return 0
        if x==ap^1: return 1
        return 2
    return 1 if x==a else 0
def count24(N):
    cnt=[0]*(N+1)
    verts=[(0,0,0)]; idx={(0,0,0):0}; steps=[]
    def rec(n):
        cnt[n]+=1
        if n==N: return
        x,y,z=verts[-1]
        for e in range(6):
            dx,dy,dz=DELTA[e]; u=(x+dx,y+dy,z+dz)
            if u in idx: continue
            dead=False
            for c in range(6):
                cx,cy,cz=DELTA[c]
                i=idx.get((u[0]-cx,u[1]-cy,u[2]-cz))
                if i is None or i<1 or i>n-1: continue
                ap = steps[i-2] if i>=2 else None
                a = steps[i-1]
                if rank24(ap,a,steps[i]) < rank24(ap,a,c): dead=True;break
            if dead: continue
            verts.append(u); idx[u]=n+1; steps.append(e)
            rec(n+1)
            verts.pop(); del idx[u]; steps.pop()
    rec(0)
    return cnt[1:]
print("entry24 direct two-step c_n:", count24(8))
