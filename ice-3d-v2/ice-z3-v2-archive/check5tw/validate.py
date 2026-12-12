"""check5tw/validate.py -- validation of the twisted tw.c on small shapes.
For shape (a, c, b) [layer Z^2/<(a,0),(b,c)>, n = a*c]:
  * every sector p: `tw matrix a c b p` == `brute Tsector a c b p` (exact ints);
  * symmetry T_p = T_p^t;
  * complement T_{n-p}(i,j) = T_p(C-1-i, C-1-j) (colex complement reverses order);
  * tr(T^N) = sum_p tr(T_p^N) for the requested N, exact (Python ints; T_p^2 via
    numpy int64 only after an a-priori bound < 2^62), to compare with euler3d.
Usage: python3 validate.py a c b N1,N2,...   (run in check5tw/, binaries built)
"""
import subprocess, sys, time
from math import comb
import numpy as np

def mat(prog, a, c, b, p):
    args = ['./tw', 'matrix'] if prog == 'tw' else ['./brute', 'Tsector']
    out = subprocess.run(args + [str(a), str(c), str(b), str(p)], capture_output=True, text=True, check=True).stdout
    return [[int(x) for x in l.split()] for l in out.strip().split('\n')]

a, c, b = map(int, sys.argv[1:4]); Ns = [int(x) for x in sys.argv[4].split(',')] if len(sys.argv) > 4 else []
n = a * c; t0 = time.time()
mats = []
for p in range(n + 1):
    A = mat('tw', a, c, b, p); Bm = mat('brute', a, c, b, p)
    sz = comb(n, p)
    assert len(A) == sz and all(len(r) == sz for r in A), f"size p={p}"
    assert A == Bm, f"tw != brute at sector p={p}"
    assert all(A[i][j] == A[j][i] for i in range(sz) for j in range(sz)), f"not symmetric p={p}"
    mats.append(A)
for p in range(n + 1):
    A, Bm = mats[p], mats[n - p]; sz = len(A)
    assert all(A[i][j] == Bm[sz - 1 - i][sz - 1 - j] for i in range(sz) for j in range(sz)), f"complement p={p}"
sums = [sum(map(sum, A)) for A in mats]
print(f"a={a} c={c} b={b} n={n}: tw==brute, symmetric, complement OK for all {n+1} sectors; "
      f"max entry {max(max(map(max, A)) for A in mats)}; total sum {sum(sums)}")
for N in Ns:
    tot = 0
    for A in mats:
        M = np.array(A, dtype=object)
        if N == 1:
            tot += sum(A[i][i] for i in range(len(A))); continue
        # exact T^2 with int64 after bound check: (T^2)_ij <= max(T) * max row sum
        mx = max(map(max, A)); rs = max(map(sum, A))
        assert mx * rs < 2**62
        Mi = np.array(A, dtype=np.int64); P2 = (Mi @ Mi)
        P2l = [[int(x) for x in row] for row in P2.tolist()]
        if N == 2: tot += sum(P2l[i][i] for i in range(len(A)))
        elif N == 3: tot += sum(P2l[i][j] * A[j][i] for i in range(len(A)) for j in range(len(A)))
        elif N == 4: tot += sum(P2l[i][j] * P2l[j][i] for i in range(len(A)) for j in range(len(A)))
        else: raise SystemExit("N<=4 only")
    print(f"a={a} c={c} b={b}: tr(T^{N}) = {tot}")
print(f"time {time.time()-t0:.1f}s")
