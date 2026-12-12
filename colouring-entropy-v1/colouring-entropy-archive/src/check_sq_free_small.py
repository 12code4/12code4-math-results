import itertools, numpy as np, sys
def paths(q,k): return [c for c in itertools.product(range(q),repeat=k) if all(c[i]!=c[i+1] for i in range(k-1))]
for q,k in [(4,3),(4,4),(5,3),(6,4),(4,5)]:
    P=paths(q,k); n=len(P)
    T=np.array([[1.0 if all(a[i]!=b[i] for i in range(k)) else 0.0 for b in P] for a in P])
    print(q,k,n,max(abs(np.linalg.eigvalsh(T))))
    # brute count of P_k x C_N for N=3 vs trace
    N=3
    if q**(k*N)<=5e6:
        cnt=0
        for cols in itertools.product(range(n),repeat=N):
            if all(all(P[cols[j]][i]!=P[cols[(j+1)%N]][i] for i in range(k)) for j in range(N)): cnt+=1
        print('  trace',round(np.trace(np.linalg.matrix_power(T,N))),'brute',cnt)
