# brute-force check of flow.cpp on n=4 (all 2^14 subsets) and n=5 (all up-sets by recursion) with random laws
from gadgets import *
import subprocess, struct, random, itertools
F=Fr
def ncs(n):
    out=[]
    def rec(pos,lab,nl,st):
        if pos==n: out.append(tuple(lab)); return
        rec(pos+1,lab+[nl],nl+1,st+[nl])
        for d in range(len(st)-1,-1,-1): rec(pos+1,lab+[st[d]],nl,st[:d+1])
    rec(0,[],0,[]); return out
def leq(a,b):  # a finer than b
    return all((a[i]==a[j])<= (b[i]==b[j]) for i in range(len(a)) for j in range(len(a)))
def upsets(elems):
    # enumerate all up-sets via recursion on elements sorted by rank (coarsest first)
    els=sorted(elems,key=lambda x:len(set(x)))   # few blocks first = coarse first
    res=[]
    def rec(i,U):
        if i==len(els): res.append(frozenset(U)); return
        x=els[i]
        # can include x only if all coarser elements are in U
        if all((y in U) for y in els[:i] if leq(x,y) and y!=x): rec(i+1,U|{x})
        rec(i+1,U)
    rec(0,set()); return res
def code(l):
    c=0
    for i,v in enumerate(l): c|=v<<(4*i)
    return c
def write_bin(fn,law):
    with open(fn,'wb') as fh:
        for k,q in law.items(): fh.write(struct.pack('<Q',code(k))); fh.write(fix(q).to_bytes(16,'little'))
random.seed(1)
for n in (4,5):
    E=ncs(n); U=upsets(E); print('n',n,'|NC|',len(E),'upsets',len(U))
    agree=0; tot=0
    for trial in range(60 if n==4 else 12):
        supp=random.sample(E,random.randint(3,len(E)))
        P={x:F(random.randint(1,50)) for x in supp}; s=sum(P.values()); P={k:v/s for k,v in P.items()}
        # Q = P pushed up a bit, sometimes too little
        Q=dict(P)
        for _ in range(random.randint(1,6)):
            a=random.choice(list(Q)); bs=[y for y in E if leq(a,y) and y!=a]
            if not bs: continue
            b=random.choice(bs); m=Q[a]*F(random.randint(1,9),10); Q[a]-=m; Q[b]=Q.get(b,0)+m
        # add strict slack: move a further sliver of every atom up to the top element
        top=max(E,key=lambda x:-len(set(x)))
        for a in list(Q):
            if a!=top and Q[a]>0: m=Q[a]*F(1,1000); Q[a]-=m; Q[top]=Q.get(top,0)+m
        if random.random()<0.5:  # perturb downward somewhere
            a=random.choice(list(Q)); bs=[y for y in E if leq(y,a) and y!=a]
            if bs: b=random.choice(bs); m=Q[a]*F(1,random.randint(20,400)); Q[a]-=m; Q[b]=Q.get(b,0)+m
        write_bin('/tmp/rt/P.bin',P); write_bin('/tmp/rt/Q.bin',Q)
        mn=min(sum(Q.get(x,0)-P.get(x,0) for x in u) for u in U if u)  # nonempty
        if mn==0: continue
        truth = mn>0
        out=subprocess.run(['./flow',str(n),'/tmp/rt/P.bin','0','/tmp/rt/Q.bin','0','lower','96','t'],capture_output=True,text=True).stdout
        verdict='VERIFIED' in out and 'NOT VERIFIED' not in out
        tot+=1; agree+= (verdict==truth)
        if verdict!=truth: print('DISAGREE',float(mn),out)
    print('n',n,'agree',agree,'/',tot)
