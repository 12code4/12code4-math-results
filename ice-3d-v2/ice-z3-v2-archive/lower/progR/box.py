# Build edge list of box n1 x n2 x n3, per-axis boundary 'f' (dangling) or 'p' (periodic); sort edges by vertex for pruning
import sys, subprocess, itertools
def box(dims, bc):
    idx={}
    for x in itertools.product(*[range(d) for d in dims]): idx[x]=len(idx)
    E=[]
    for x in idx:
        for ax in range(3):
            y=list(x); y[ax]+=1
            if y[ax]<dims[ax]: E.append((idx[x],idx[tuple(y)]))
            elif bc[ax]=='p': y[ax]=0; E.append((idx[x],idx[tuple(y)]))
            else: E.append((idx[x],-1))
            if x[ax]==0 and bc[ax]=='f': E.append((idx[x],-1))
    E.sort(key=lambda e: max(e))
    return len(idx),E
def count(dims,bc):
    nv,E=box(dims,bc)
    s=f"{nv} {len(E)}\n"+"\n".join(f"{u} {v}" for u,v in E)
    return int(subprocess.run(["./brute"],input=s,capture_output=True,text=True).stdout)
if __name__=="__main__":
    dims=tuple(map(int,sys.argv[1:4])); bc=sys.argv[4]
    print(dims,bc,count(dims,bc))
