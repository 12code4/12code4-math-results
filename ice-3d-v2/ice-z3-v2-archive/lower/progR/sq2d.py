# 2D control: square ice (in-degree 2 of 4). Y_j: free strip of width j with dangling ends;
# in-row in-degree must be 1 - a_s + b_s. Built straight from the definition (enumerate the j+1 row edges).
import numpy as np, math
def Y(j):
    o=np.arange(2**(j+1)); n=2**j
    e=np.stack([((o>>s)&1)+(1-((o>>(s+1))&1)) for s in range(j)],axis=1)
    T=np.zeros((n,n))
    for a in range(n):
        av=np.array([(a>>s)&1 for s in range(j)])
        b=e-1+av; ok=np.all((b>=0)&(b<=1),axis=1)
        np.add.at(T[a],(b[ok]<<np.arange(j)).sum(axis=1),1)
    assert (T==T.T).all()
    return max(np.linalg.eigvalsh(T))
J=12
rho={j:Y(j) for j in range(1,J+1)}
lieb=(4/3)**1.5
print("Lieb (4/3)^{3/2} = %.10f"%lieb)
for p in range(1,11):
    for r in range(1,6):
        if p+2*r<=J:
            v=math.exp((math.log(rho[p+2*r])-math.log(rho[2*r]))/p)
            print("p=%d r=%d  bound %.6f  %s"%(p,r,v,"OK" if v<lieb else "EXCEEDS LIEB"))
