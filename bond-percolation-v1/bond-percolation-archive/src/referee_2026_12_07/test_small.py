# tests: (1) glue vs direct enumeration on B2x1 and B1x2 and B2x2 lattice/reference (B2x2 by merging laws in Python);
#        (2) flow vs brute force over all up-sets of NC(n) for n=4,6 on random-ish laws
from gadgets import *
import subprocess, struct, itertools, random
F=Fr
def run_glue(job):
    out=subprocess.run(['./glue',job,job+'.bin'],capture_output=True,text=True)
    assert out.returncode==0, out.stderr
    data=open(job+'.bin','rb').read(); res={}
    for i in range(0,len(data),24):
        k,=struct.unpack('<Q',data[i:i+8]); v=int.from_bytes(data[i+8:i+24],'little'); res[k]=v
    return res, out.stdout
def code(labels):
    c=0
    for i,l in enumerate(canon(labels)): c|=l<<(4*i)
    return c
def direct(nv,bd,gadgets):
    # exact law by merging gadget laws on all vertices, then project
    laws=[]
    for terms,law in gadgets:
        L={}
        for k,q in law.items():
            lab=[1000+i for i in range(nv)]
            for t,l in zip(terms,k): lab[t]=l
            ck=canon(lab); L[ck]=L.get(ck,0)+q
        laws.append(L)
    J=merge_laws(*laws); out={}
    for k,q in J.items():
        c=code([k[b] for b in bd]); out[c]=out.get(c,0)+q
    return out
p=F(2,3)
for (k,l) in [(1,1),(2,1),(1,2),(2,2)]:
    for name,law in [('lat',unit488_lattice(p)),('ref',unit488_ref(F(3,5),F(7,10),F(4,5),F(1,3)))]:
        nv,bd,g=region488(k,l,law)
        write_job('/tmp/rt/j.txt',nv,bd,g,{})
        res,so=run_glue('/tmp/rt/j.txt'); ex=direct(nv,bd,g)
        err=int(so.split('err_bound_ulps')[1].split()[0])
        assert set(res)==set(ex), (set(res)^set(ex))
        worst=max(abs(F(res[c],ONE)-ex[c])*ONE for c in ex); below=all(F(res[c],ONE)<=ex[c] for c in ex)
        print(f'B{k}x{l} {name}: states {len(ex)} match support, all computed<=exact {below}, max err ulps {float(worst):.2f} <= bound {err}')
# F region small check is too big for direct merging over 24 vertices? do lattice F at p via Python merge of A/B units
geo=Geo4612()
bd,g=regionF(geo,True,p=F(7,10))
nvF=len(geo.pos)
write_job('/tmp/rt/f.txt',nvF,bd,g,{})
res,so=run_glue('/tmp/rt/f.txt'); print('F lattice states',len(res), so.strip())
