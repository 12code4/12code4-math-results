"""Independent PT-automaton check (Claude PM), square lattice only.
State = step suffix (oldest first), canonical = min over the 8 dihedral images.
Trim oldest while len(steps) + L1(oldest vertex, current) > k."""
import sys
from fractions import Fraction
D=[(1,0),(-1,0),(0,1),(0,-1)]
G=[lambda x,y:(x,y),lambda x,y:(-x,y),lambda x,y:(x,-y),lambda x,y:(-x,-y),
   lambda x,y:(y,x),lambda x,y:(-y,x),lambda x,y:(y,-x),lambda x,y:(-y,-x)]
def canon(st): return min(tuple(g(*s) for s in st) for g in G)
def verts(st):
    x=y=0; vs=[(0,0)]
    for dx,dy in reversed(st): x-=dx; y-=dy; vs.append((x,y))
    return vs  # current first, then older; vs[-1] = oldest
def child(st,e,k):
    vs=verts(st)
    if e in vs[1:]: return None
    st=list(st)+[e]
    while st:
        vs=verts(tuple(st)); ox,oy=vs[-1]
        if len(st)+abs(ox)+abs(oy)>k: st.pop(0)
        else: break
    return canon(tuple(st))
def build(k):
    idx={():0}; order=[()]; rows=[]
    i=0
    while i<len(order):
        st=order[i]; r={}
        for e in D:
            c=child(st,e,k)
            if c is None: continue
            if c not in idx: idx[c]=len(order); order.append(c)
            r[idx[c]]=r.get(idx[c],0)+1
        rows.append(r); i+=1
    return rows
def counts(rows,n):
    v=[1]*len(rows); out=[]
    for _ in range(n):
        v=[sum(m*v[j] for j,m in r.items()) for r in rows]; out.append(v[0])
    return out
def bound(rows):
    v=[1.0]*len(rows)
    for _ in range(3000):
        w=[v[i]+sum(m*v[j] for j,m in r.items()) for i,r in enumerate(rows)]
        s=max(w); v=[a/s for a in w]
    x=[int(a*2**40)+1 for a in v]
    lam=max(Fraction(sum(m*x[j] for j,m in r.items()),x[i]) for i,r in enumerate(rows))
    return len(rows),lam
for k in map(int,sys.argv[1:]):
    rows=build(k); n,lam=bound(rows)
    print(k,n,f"{float(lam):.9f}","counts",counts(rows,min(k,10)))
