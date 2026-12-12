import sys, gsfast, gscore
from math import gcd
n, M = int(sys.argv[1]), int(sys.argv[2]); r=2*n-2; ps=gscore.primes_upto(r)
G = gsfast.gs(n, M); assert G[-1]==M
el = {}
for a in G:
    b,c = gsfast.pieces(n,M,a,ps)
    if b < 2*n: el[a] = [x for x in (b,c) if 2*n*x > M]
d1 = {}
for a,h in el.items():
    for x in h: d1[x] = d1.get(x,0)+1
sv = sorted(v for v in d1 if M//v <= 2*n-1)
lcm = lambda a,b: a//gcd(a,b)*b; cd = lambda a,b: -(-a//b)
fl = {v:M//v for v in sv}
res = []
for i in range(len(sv)):
  for j in range(i+1,len(sv)):
    u2 = fl[sv[i]]+fl[sv[j]]-cd(M,lcm(sv[i],sv[j]))
    for k in range(j+1,len(sv)):
      x=sv[k]; u3 = u2+fl[x]-cd(M,lcm(sv[i],x))-cd(M,lcm(sv[j],x))
      V={sv[i],sv[j],x}
      dem = d1[sv[i]]+d1[sv[j]]+d1[x]
      if u3 < min(dem, n+3): res.append((u3, dem, sv[i], sv[j], x))
print('n',n,'M',M,'small',len(sv),'triples with Bonf < min(demG, n+3):',len(res))
res.sort(); print(res[:10])
# max single demand vs floor(M/v)
print('max d1/floor(M/v):', max((d1[v]/(M//v), v, d1[v], M//v) for v in sv))
