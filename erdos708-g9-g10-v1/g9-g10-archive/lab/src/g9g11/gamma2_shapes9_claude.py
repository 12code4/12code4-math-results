# Erdős #708 (2026-12-13, Claude): count the band-prime multigraph shapes of the class Γ₂ for 9-sets
# (9 elements s·p_i·p_j, at most 6 band primes, every band prime in >= 3 elements; repeated edges allowed).
# Output: survivors with prefix labels, number of shapes up to relabelling, shapes by number of primes.
import itertools
V=6
edges=[(i,j) for i in range(V) for j in range(i,V)]
perms=list(itertools.permutations(range(V)))
seen={}; 
def deg_of(S):
    deg=[0]*V
    for e in S:
        i,j=edges[e]; deg[i]+=1
        if j!=i: deg[j]+=1
    return deg
n=0
for S in itertools.combinations_with_replacement(range(len(edges)),9):
    deg=deg_of(S)
    used=[v for v in range(V) if deg[v]>0]
    # require used vertices to be 0..k-1 (labelled prefix) to cut symmetry cheaply
    if used!=list(range(len(used))): continue
    if any(deg[v]<3 for v in used): continue
    # max multiplicity 9 (cofactors 1..9 distinct) automatically
    n+=1
    best=min(tuple(sorted(tuple(sorted((p[edges[e][0]],p[edges[e][1]]))) for e in S)) for p in perms[:1] ) if False else None
    key=None
    k=len(used)
    for p in itertools.permutations(range(k)):
        f=tuple(sorted(tuple(sorted((p[edges[e][0]],p[edges[e][1]]))) for e in S))
        if key is None or f<key: key=f
    seen[key]=k
from collections import Counter
print(n, len(seen), Counter(seen.values()))
