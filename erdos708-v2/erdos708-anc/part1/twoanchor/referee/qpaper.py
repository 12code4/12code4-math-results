from q1 import *
tot=0
for n in range(15,65):
    R0=R_least(n,1); f=0; ds=set(); Ms=[]
    for M in range(n*n,R0*R0):
        for d in admissible(n,M):
            p=SPF[d];u=d//p;q=M//d;th=theta_of(d,n,M)
            ok = th<1 and (q-u+1>n or th*(n-q+u-1)<=u-1)
            if not ok: f+=1; ds.add(d); Ms.append(M)
    tot+=f
    if f: print(n,f,min(Ms),max(Ms),sorted(ds))
print("total",tot)
