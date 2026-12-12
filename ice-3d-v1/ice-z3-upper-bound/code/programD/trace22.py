# tr(T^N) for the 2x2 layer from tw's sector matrices; compare with brute Eulerian counts
import subprocess, sys
from fractions import Fraction
def mat(m,k,p):
    out=subprocess.run(['./tw','matrix',str(m),str(k),str(p)],capture_output=True,text=True,check=True).stdout
    return [[int(x) for x in l.split()] for l in out.strip().split('\n')]
def mul(A,B):
    n=len(A); return [[sum(A[i][t]*B[t][j] for t in range(n)) for j in range(n)] for i in range(n)]
m,k=int(sys.argv[1]),int(sys.argv[2]); Ns=[int(x) for x in sys.argv[3].split(',')]
mats=[mat(m,k,p) for p in range(m*k+1)]
for A in mats:
    assert all(A[i][j]==A[j][i] for i in range(len(A)) for j in range(len(A))), "not symmetric"
for p in range(m*k+1):  # complement symmetry: sector p vs m*k-p (reverse colex order)
    A,B=mats[p],mats[m*k-p]; n=len(A)
    assert all(A[i][j]==B[n-1-i][n-1-j] for i in range(n) for j in range(n)), "complement"
for N in Ns:
    tot=0
    for A in mats:
        P=A
        for _ in range(N-1): P=mul(P,A)
        tot+=sum(P[i][i] for i in range(len(A)))
    print(f"{m}x{k}: tr(T^{N}) = {tot}")
