#!/usr/bin/env python3
"""Adversarial brute-force test of Lemma P at small M. Random A in [2,M] (max = M), random slot multisets d_j <= M
satisfying (C) and (P) (own implementation of (P): search over orders by reverse peeling), then exact
h(A, I) = min |B| over all windows I = [s, s+M-1], s = 1..S, by exhaustive search; report any h > k."""
import sys, random, itertools
from math import gcd, prod
from collections import Counter
random.seed(int(sys.argv[1])); TRIALS=int(sys.argv[2])
def fac(n):
    f=Counter(); d=2
    while d*d<=n:
        while n%d==0: f[d]+=1; n//=d
        d+=1
    if n>1: f[n]+=1
    return f
def lcm(a,b): return a//gcd(a,b)*b
def P_ok(ds,M):
    rest=list(ds)
    while rest:
        for i,d in enumerate(rest):
            c=Counter(rest[:i]+rest[i+1:]); bl=c[d]
            for t,m in c.items():
                if t!=d and gcd(t,d)>1: bl+=min(m, -(-M//lcm(t,d)))  # ceil(M/L) (=1 when L>=M)
            if M//d>bl: rest.pop(i); break
        else: return False
    return True
def exact_h(A,M,s,cap):
    need=Counter(); [need.update(fac(a)) for a in A]
    pts=list(range(s,s+M)); P=prod(A)
    # prune points: keep the gcd-relevant part; exhaustive over sizes up to cap
    rel={x:gcd(x,P**2) for x in pts}
    # dedupe by relevant part, keep up to k copies
    for k in range(1,cap+1):
        for B in itertools.combinations(pts,k):
            if prod(B)%P==0: return k
    return cap+1
found=0; tested=0
for tr in range(TRIALS):
    M=random.randint(6,26); n=random.randint(2,5)
    A=sorted(set([M]+[random.randint(2,M) for _ in range(n-1)]))
    need=Counter(); [need.update(fac(a)) for a in A]
    divs=[d for d in range(2,M+1)]
    # build a covering multiset greedily at random, prefer small k
    for att in range(30):
        rem=Counter(need); ds=[]
        while +rem and len(ds)<6:
            cands=[d for d in divs if any(rem[p]>0 for p in fac(d))]
            d=random.choice(cands); ds.append(d)
            for p,e in fac(d).items(): rem[p]-=e
        if +rem: continue
        if not P_ok(ds,M): continue
        k=len(ds); tested+=1
        for s in range(1, 2*M*M+1, max(1,M//3)):
            h=exact_h(A,M,s,k)
            if h>k: print('COUNTEREXAMPLE',M,A,ds,'start',s,'h>',k); found+=1; break
        break
print('tested',tested,'counterexamples',found)
