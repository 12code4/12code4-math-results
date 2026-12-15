#!/usr/bin/env python3
"""Referee test (independent of the proof's counting): for each OK certificate, pick many windows I
(random starts, plus starts aligned to multiples of moduli and their lcms), run the placement of Lemma P's
proof with ADVERSARIAL choices (each slot takes, among allowed points, the one that is a multiple of the most
other moduli, ties random), in every valid order we can find (verifier order + random valid orders), and check
that a point always exists and prod A | prod B with |B| <= k."""
import sys, random
from math import gcd, prod
from collections import Counter
random.seed(int(sys.argv[1]) if len(sys.argv)>1 else 1)
NW = int(sys.argv[2]) if len(sys.argv)>2 else 30
def lcm(a,b): return a//gcd(a,b)*b
def valid_orders(ds, M, tries=4):
    """random peeling orders (reverse greedy with random pick among satisfiable)"""
    outs=[]
    for _ in range(tries):
        rest=list(ds); rev=[]
        while rest:
            cand=[]
            for i,d in enumerate(rest):
                c=Counter(rest[:i]+rest[i+1:]); bl=c[d]
                for t,m in c.items():
                    if t!=d and gcd(t,d)>1: bl+=min(m, 1 if lcm(t,d)>=M else -(-M//lcm(t,d)))
                if M//d>bl: cand.append(i)
            if not cand: return outs
            i=random.choice(cand); rev.append(rest.pop(i))
        outs.append(rev[::-1])
    return outs
def place(order, start, M):
    used=[]  # (x, d)
    for d in order:
        first = -(-start//d)*d
        pts=[x for x in range(first, start+M, d) if all(gcd(d,e)==1 or x!=y for (y,e) in used)]
        if not pts: return None
        # adversarial: point divisible by many other moduli
        sc=[(sum(1 for e in order if x%e==0), random.random(), x) for x in pts]
        x=max(sc)[2]; used.append((x,d))
    return used
bad=0; n=0
for line in sys.stdin:
    if not line.startswith('OK'): continue
    head,rest=line.split('slots:'); ds_s,A_s=rest.split('set:')
    ds=list(map(int,ds_s.split())); A=list(map(int,A_s.split())); M=max(A); PA=prod(A)
    orders=valid_orders(ds,M)
    if not orders: print('NOORDER',line.strip()); bad+=1; continue
    starts=[random.randrange(1,10**15) for _ in range(NW)]
    for d in set(ds):
        for k in (0,1,-1): starts.append(random.randrange(1,10**9)*d + k)
    for a in ds:
        for b in ds:
            L=lcm(a,b)
            if L<M*M: starts.append(random.randrange(1,10**6)*L - random.randrange(0,M))
    for o in orders:
        for s in starts:
            s=max(s,1); u=place(o,s,M); n+=1
            if u is None: print('STUCK',s,o,line.strip()); bad+=1; break
            B=set(x for x,_ in u)
            if len(B)>len(ds) or prod(B)%PA: print('FAILDIV',s,o,line.strip()); bad+=1; break
print('greedy trials',n,'bad',bad, file=sys.stderr)
