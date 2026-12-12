# Hybrid greedy certificate (own code). Classes processed in an order; class i gets mu_i distinct free
# multiples. Occupied multiples of beta_i from an earlier class j number <= min(mu_j, ceil(L/u_j)),
# u_j = beta_j/gcd(beta_i,beta_j); classes whose u_j is divisible by a common u share <= ceil(L/u).
from math import gcd
def hloss(L, items):
    # items: list of (u, mu). group each item under a divisibility-minimal u.
    us=sorted(set(u for u,_ in items)); mins=[]
    for u in us:
        if not any(u%v==0 for v in mins): mins.append(u)
    grp={v:0 for v in mins}
    for u,m in items:
        v=next(v for v in mins if u%v==0)
        grp[v]+=min(m,-(-L//u))
    return min(L, sum(min(-(-L//v),g) for v,g in grp.items()))
def slack(M,b,cls,rem):
    items=[(b2//gcd(b,b2),len(cls[b2])) for b2 in rem if b2!=b]
    return min(L-hloss(L,items)-len(cls[b]) for L in (M//b,M//b+1))
def hscore(M,T):
    cls={}
    for a,b in T.items(): cls.setdefault(b,[]).append(a)
    rem=set(cls); worst=10**9
    while rem:
        bs,bsl=None,None
        for b in rem:
            s=slack(M,b,cls,rem)
            if bsl is None or s>bsl: bs,bsl=b,s
        worst=min(worst,bsl)
        if bsl<0: return bsl
        rem.discard(bs)
    return worst
