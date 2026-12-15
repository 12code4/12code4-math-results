import math, itertools
n=19
def win(k,s,A,B):
    lo,hi=max(0,3-k),min(4,7-k)
    if s in A: lo,hi=max(lo,3-k),min(hi,3)   # alpha=0 representative (sizes same for alpha=1)
    if s in B: lo,hi=max(lo,0),min(hi,6-k)
    return hi-lo+1
def evalorder(order,A,B):
    k=[0]*n; peak=0; work=0
    for (a,b) in order:
        k[a]+=1;k[b]+=1
        sz=1
        for s in range(n): sz*=win(k[s],s,A,B)
        peak=max(peak,sz); work+=sz
    return peak,work
def vs(m,steps=(1,3,7)):
    E=[((m*i)%n,(m*(i+s))%n) for i in range(n) for s in steps]
    order=[];added=set()
    for v in range(n):
        for (a,b) in E:
            if (a==v and b in added) or (b==v and a in added): order.append((a,b))
        added.add(v)
    return order
best=[]
for m in [1,5,6,8,2]:
    o=vs(m)
    first=[];k=[0]*n
    for (a,b) in o:
        k[a]+=1;k[b]+=1
        for s in (a,b):
            if k[s]==6 and s not in first: first.append(s)
    lastt=[]; seen=set()
    for (a,b) in o:
        for s in (a,b):
            if s not in seen: seen.add(s); lastt.append(s)
    lastt=lastt[::-1]
    for na in range(0,5):
        for nb in range(0,5):
            if na+nb>5: continue
            A=set(lastt[:na]); B=set(first[:nb])
            p,w=evalorder(o,A,B)
            runs=2**(na+nb)
            best.append((w*runs,p,m,na,nb))
best.sort()
for r in best[:15]: print(r[0]/1e9,'Gupd/pass',r[1]/1e6,'Mpeak',r[2:])
print([r for r in best if r[1]<1.6e8][:8])
