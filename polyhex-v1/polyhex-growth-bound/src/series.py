import sys, warnings
warnings.filterwarnings("ignore")
import dfs_state as G
R = int(sys.argv[1]); N = int(sys.argv[2])
tlist, types, outs = G.build(R, verbose=False)
var, rules = G.equations(tlist, types, outs)
# power series iteration: coefficients up to N
nv = len(rules)
Y = [[0]*(N+1) for _ in range(nv)]
def mul(a, b):
    c = [0]*(N+1)
    for i, x in enumerate(a):
        if x:
            for j in range(N+1-i):
                c[i+j] += x*b[j]
    return c
for it in range(N):
    new = []
    for rr in rules:
        s = [0]*(N+1)
        for term in rr:
            p = [1]+[0]*N
            for j in term:
                p = mul(p, Y[j])
            # times x
            for k in range(N, 0, -1):
                s[k] += p[k-1]
        new.append(s)
    Y = new
root = var[(types[('root', G.tomask([(0,0)]))], 0)]
A = [0,1,3,11,44,186,814,3652,16689,77359,362671,1716033,8182213]
for n in range(1, N+1):
    print(n, Y[root][n], n*A[n] if n < len(A) else '', round(Y[root][n]/(n*A[n]),3) if n < len(A) else '')
