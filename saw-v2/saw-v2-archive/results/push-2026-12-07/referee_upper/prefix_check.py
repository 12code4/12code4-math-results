# Independent check of rows of depth <= 7 (no trimming possible at K=16 in Z^4) against the run's x file.
import sys, itertools, numpy as np
from fractions import Fraction
D=4; BN=539725495624; BD=79395317564
dirs=[]
for a in range(D):
    for s in (1,-1):
        v=[0]*D; v[a]=s; dirs.append(tuple(v))
G=[]
for perm in itertools.permutations(range(D)):
    for sg in range(1<<D):
        m=[0]*(2*D)
        for c in range(2*D):
            a,s=c//2,c%2
            m[c]=2*perm[a]+(s^((sg>>a)&1))
        G.append(m)
def canon(w): return min(tuple(g[c] for c in w) for g in G)
def ok(w,c):
    p=[0]*D; pts={tuple(p)}
    for s in w:
        p=[p[i]+dirs[s][i] for i in range(D)]; pts.add(tuple(p))
    q=tuple(p[i]+dirs[c][i] for i in range(D))
    return q not in pts
f=open(sys.argv[1],'rb'); nr=int(np.frombuffer(f.read(8),dtype='<u8')[0]); x=np.fromfile(f,dtype='<u8',count=3000000)
idx={():0}; words=[()]; q=0; worst=Fraction(0); checked=0; viol=0
while q < len(words) and len(words[q])<=7:
    w=words[q]; tl=[]; ml=[]
    for c in range(2*D):
        if not ok(w,c): continue
        k=canon(w+(c,))
        if k not in idx: idx[k]=len(words); words.append(k)
        j=idx[k]
        if j in tl: ml[tl.index(j)]+=1
        else: tl.append(j); ml.append(1)
    acc=sum(m*int(x[j]) for j,m in zip(tl,ml)); xi=int(x[q])
    r=Fraction(acc,xi); worst=max(worst,r); checked+=1
    if acc*BD>BN*xi: viol+=1
    q+=1
print("rows checked",checked,"states numbered",len(words),"violations",viol,"max ratio",float(worst), worst<=Fraction(BN,BD))
print("row0",int(x[0]),"x1",int(x[1]),"8*x1/x0",8*int(x[1])/int(x[0]))
