import itertools, math, sys
n=19; steps=[1,3,7]
def rng(k):  # feasible window for u_s=a_s+3-in after k processed edges
    return (max(0,3-k), min(4,7-k))
def edges_mult(m):
    E=[]
    for i in range(n):
        for s in steps:
            E.append(((i*1)%n,(i+s)%n))
    # relabel by multiplier m: vertex x -> m*x
    return [((m*a)%n,(m*b)%n) for a,b in E]
def peak(order):
    k=[0]*n; best=0; work=0
    def size():
        p=1
        for s in range(n):
            lo,hi=rng(k[s]); p*=hi-lo+1
        return p
    cur=size()
    for (a,b) in order:
        k[a]+=1;k[b]+=1
        cur=size(); best=max(best,cur); work+=cur
    return best,work
def vertex_sweep(E):
    # process vertices 0..n-1 in order; when adding v, process edges to already-added vertices
    adj={}
    order=[]; added=set()
    for v in range(n):
        for (a,b) in E:
            if (a==v and b in added) or (b==v and a in added): order.append((a,b))
        added.add(v)
    return order
for m in range(1,10):
    E=edges_mult(m)
    o=vertex_sweep(E)
    assert len(o)==57
    print(m, sorted(set(min(abs(a-b),n-abs(a-b)) for a,b in E)), peak(o))
