import itertools
from lat import hnf_list, minl1, reduce
def member(B,p): return reduce(B,p)==(0,0,0)
G=[]
for perm in itertools.permutations(range(3)):
    for sg in itertools.product((1,-1),repeat=3):
        G.append((perm,sg))
def apply_inv(g,p):
    perm,sg=g  # g(x)_i = sg[i]*x[perm[i]]; inverse: x[perm[i]] = sg[i]*p[i]
    x=[0,0,0]
    for i in range(3): x[perm[i]]=sg[i]*p[i]
    return tuple(x)
def hnf_of(memb, n):
    a=next(x for x in range(1,n+1) if memb((x,0,0)))
    c=next(y for y in range(1,n+1) if any(memb((x,y,0)) for x in range(a)))
    b=next(x for x in range(a) if memb((x,c,0)))
    f=next(z for z in range(1,n+1) if any(memb((x,y,z)) for x in range(a) for y in range(c)))
    d,e=next((x,y) for y in range(c) for x in range(a) if memb((x,y,f)))
    return ((a,0,0),(b,c,0),(d,e,f))
def canon(B):
    n=B[0][0]*B[1][1]*B[2][2]
    return min(hnf_of(lambda p,g=g: member(B,apply_inv(g,p)), n) for g in G)
def classes(n):
    seen={}
    for B in hnf_list(n):
        if minl1(B)<3: continue
        C=canon(B)
        seen.setdefault(C,0); seen[C]+=1
    return seen
if __name__=="__main__":
    import sys
    for n in range(int(sys.argv[1]),int(sys.argv[2])+1):
        s=classes(n); print(n,len(s),sum(s.values()),flush=True)
