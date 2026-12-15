from math import isqrt
N=9449
spf=list(range(N+1))
for i in range(2,isqrt(N)+1):
    if spf[i]==i:
        for j in range(i*i,N+1,i):
            if spf[j]==j: spf[j]=i
def fac(x):
    f=[]
    while x>1:
        p=spf[x]; f.append(p); x//=p
    return f
def inpool(x,M):
    if not (10*x>M and x<=M): return False
    f=fac(x)
    if len(f)<2: return False            # composite
    band=lambda p: 10*p*p>M and p*p<10*M
    for p in f:
        if p>=11 and not p*p<10*M: return False   # (e)
        if p>=13 and not band(p): return False    # (g): primes >=13 are band
    nb=sum(1 for p in f if band(p))
    if nb>2: return False
    s=1
    for p in f:
        if not band(p): s*=p
    if nb==2 and s>9: return False
    return True
passM=[];partB=[]
for M in range(539,N+1):
    if not inpool(M,M): continue
    P=[x for x in range(M//10+1,M+1) if inpool(x,M)]
    ok=True
    for p in set(fac(M)):
        if p>=11 and sum(1 for x in P if x%p==0)<3: ok=False
    if not ok: continue
    passM.append(M)
    f=fac(M); band=lambda p: 10*p*p>M and p*p<10*M
    nb=sum(1 for p in f if band(p))
    if M>=3000 and nb==2: partB.append(M)
print(len(passM),len(partB),len(passM)-len(partB))
open('passM.txt','w').write("\n".join(map(str,passM)))
open('partB.txt','w').write("\n".join(map(str,partB)))
