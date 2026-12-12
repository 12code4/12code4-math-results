"""Independent check of row sums: sum_{a,b in sector p} T(a,b) = [z^p] of
   sum over orientations O of the m x k layer of prod_s f(indeg_s - 2),
   f(0) = 1 + z, f(+1) = 1 (a_s = 0, b_s = 1), f(-1) = z (a_s = 1, b_s = 0), f(+-2) = 0.
Computed by a plain 2^m-state column-edge transfer in Python with exact polynomials
(written separately from tw.c: enumerates row-edge orientations explicitly)."""
import sys
m,k=int(sys.argv[1]),int(sys.argv[2])
def padd(P,Q):
    R=[0]*max(len(P),len(Q))
    for i,x in enumerate(P): R[i]+=x
    for i,x in enumerate(Q): R[i]+=x
    return R
def pmul(P,Q):
    R=[0]*(len(P)+len(Q)-1)
    for i,x in enumerate(P):
        if x:
            for j,y in enumerate(Q): R[i+j]+=x*y
    return R
F={0:[1,1],1:[1],-1:[0,1]}
# row matrix: R[L][U] = sum over row-edge orientations o of prod_i f(indeg_i - 2)
# indeg_i = (row) o_{i-1} + 1 - o_i  (o_i = 1: edge i->i+1 points into i+1) + (col) L_i + 1 - U_i
R={}
for L in range(2**m):
    for U in range(2**m):
        tot=[0]
        for o in range(2**m):
            w=[1]
            for i in range(m):
                ind=((o>>((i-1)%m))&1)+1-((o>>i)&1)+((L>>i)&1)+1-((U>>i)&1)
                d=ind-2
                if d not in F: w=None;break
                w=pmul(w,F[d])
            if w: tot=padd(tot,w)
        R[(L,U)]=tot
# tr(R^k): sum over wrap g
total=[0]
for g in range(2**m):
    vec={g:[1]}
    for r in range(k):
        nv={}
        for L,P in vec.items():
            for U in range(2**m):
                Q=R[(L,U)]
                if any(Q): nv[U]=padd(nv.get(U,[0]),pmul(P,Q))
        vec=nv
    total=padd(total,vec.get(g,[0]))
for p,c in enumerate(total): print(p,c)
