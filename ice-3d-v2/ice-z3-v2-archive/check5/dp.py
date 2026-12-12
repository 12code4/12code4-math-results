# edge-by-edge DP: number of orientations of the m x k layer torus with in-degree vector r
def count(m,k,r):
    n=m*k; edges=[]
    for j in range(k):
        for i in range(m):
            x=i+m*j; edges.append((x,(i+1)%m+m*j)); edges.append((x,i+m*((j+1)%k)))
    last={}
    for e,(u,v) in enumerate(edges): last[u]=e; last[v]=e
    states={tuple(r):1}
    for e,(u,v) in enumerate(edges):
        new={}
        for s,c in states.items():
            for head,tail in ((v,u),(u,v)):
                if s[head]==0: continue
                t=list(s); t[head]-=1
                if last[u]==e and t[u]!=0: continue
                if last[v]==e and t[v]!=0: continue
                t=tuple(t); new[t]=new.get(t,0)+c
        states=new
    return sum(states.values())
m,k=4,5
print('T(0,0) =',count(m,k,[2]*20))
tot=0
for b in range(20):
    r=[2]*20; r[0]-=1; r[b]+=1   # a=e_0, in-degree 2-a+b
    tot+=count(m,k,r)
print('sum_b T(e0,b) over |b|=1 =',tot)
