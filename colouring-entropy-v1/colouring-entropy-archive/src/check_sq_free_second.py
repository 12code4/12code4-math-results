"""Independent validation:
 (a) dense T_k from the definition; tr(T_k^N) (exact integers) == brute-force count of proper
     q-colourings of P_k x C_N (backtracking over the grid);
 (b) dense Perron root (numpy eigvalsh) vs the C program's certified enclosure.
"""
import itertools, subprocess, sys
import numpy as np

def states(q, k):
    return [a for a in itertools.product(range(q), repeat=k) if all(a[i] != a[i+1] for i in range(k-1))]

def Tmat(q, k):
    S = states(q, k)
    A = np.array([[int(all(x != y for x, y in zip(a, b))) for b in S] for a in S], dtype=object)
    return S, A

def trpow(A, N):
    n = A.shape[0]
    M = np.identity(n, dtype=object)
    for _ in range(N):
        M = M.dot(A)
    return sum(M[i, i] for i in range(n))

def brute(q, k, N):
    """count proper colourings of P_k x C_N: vertices (i,t), i in [k], t in Z_N."""
    V = [(i, t) for t in range(N) for i in range(k)]
    def nbrs(i, t):
        out = []
        if i > 0: out.append((i-1, t))
        if i < k-1: out.append((i+1, t))
        out.append((i, (t-1) % N)); out.append((i, (t+1) % N))
        return out
    col = {}
    def rec(idx):
        if idx == len(V): return 1
        v = V[idx]; tot = 0
        used = {col[w] for w in nbrs(*v) if w in col}
        for c in range(q):
            if c not in used:
                col[v] = c; tot += rec(idx+1); del col[v]
        return tot
    return rec(0)

ok = True
for q, k, Ns in [(3, 1, [3, 4, 5]), (3, 2, [3, 4, 5, 6]), (3, 3, [3, 4, 5]), (3, 4, [3, 4]), (4, 2, [3, 4, 5]),
                 (4, 3, [3, 4]), (5, 2, [3, 4]), (5, 3, [3]), (6, 2, [3])]:
    S, A = Tmat(q, k)
    for N in Ns:
        t, b = trpow(A, N), brute(q, k, N)
        print(f"q={q} k={k} N={N}: tr(T^N)={t} brute={b} {'OK' if t == b else 'MISMATCH'}")
        ok &= (t == b)

for q, k in [(3, 3), (3, 6), (3, 8), (4, 4), (4, 6), (5, 4), (5, 5), (6, 3), (6, 4)]:
    S, A = Tmat(q, k)
    lam = np.linalg.eigvalsh(A.astype(float)).max()
    r = subprocess.run(["./lam", str(q), str(k), "3000", "1e-15", "0"], capture_output=True, text=True,
                       env={"OMP_NUM_THREADS": "2"}).stdout
    lo = float(r.split("lo=")[1].split()[0]); hi = float(r.split("hi=")[1].split()[0])
    good = lo - 1e-12 * lam <= lam <= hi + 1e-12 * lam
    print(f"q={q} k={k} |S|={len(S)} dense lambda={lam:.15f}  C enclosure [{lo:.15f}, {hi:.15f}] {'OK' if good else 'BAD'}")
    ok &= good
print("ALL OK" if ok else "FAILURES")
