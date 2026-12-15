import random, math
n=19; steps=[1,3,7]
W=[2,3,4,5,4,3,2]
E=[(i,(i+s)%n) for i in range(n) for s in steps]
def logsize(k): return sum(math.log2(W[x]) for x in k)
def greedy(seed):
    rnd=random.Random(seed); k=[0]*n; rem=E[:]; order=[]; peak=0; work=0
    while rem:
        best=None
        for e in rem:
            a,b=e; k2=k[:]; k2[a]+=1; k2[b]+=1
            sc=(logsize(k2)+rnd.random()*0.3, -(k[a]+k[b]))
            if best is None or sc<best[0]: best=(sc,e)
        e=best[1]; rem.remove(e); order.append(e); k[e[0]]+=1; k[e[1]]+=1
        ls=logsize(k); peak=max(peak,ls); work+=2**ls
    return peak,work,order
res=[]
for s in range(300):
    p,w,o=greedy(s); res.append((p,w,s,o))
res.sort()
for p,w,s,o in res[:5]: print(round(p,3), 2**p/1e6, w/1e9, s)
import json; json.dump(res[0][3],open('order.json','w'))
