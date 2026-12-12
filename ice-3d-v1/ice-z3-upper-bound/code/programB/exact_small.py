"""Exact checks for small layers: (i) brute-force the layer table N(d) by
enumerating all 2^(2mk) in-layer orientations and compare with the C table;
(ii) build T exactly (Python ints), check symmetry and tr(T^N)."""
import sys, itertools

def layer_edges(m, k):
    E = []
    for y in range(k):
        for x in range(m):
            s = x + m*y
            E.append((s, (x+1) % m + m*y))      # axis-1 edge
            E.append((s, x + m*((y+1) % k)))    # axis-2 edge
    return E

def brute_N(m, k):
    n = m*k; E = layer_edges(m, k); tab = {}
    for o in range(1 << len(E)):
        deg = [0]*n
        for i, (u, v) in enumerate(E):
            deg[v if (o >> i) & 1 else u] += 1
        if all(1 <= x <= 3 for x in deg):
            idx = sum((deg[s]-1)*3**s for s in range(n))
            tab[idx] = tab.get(idx, 0) + 1
    return tab

def matmul(A, B):
    n = len(A); Bt = list(zip(*B))
    return [[sum(a*b for a, b in zip(row, col)) for col in Bt] for row in A]

def main(m, k, fn, Nmax):
    n = m*k
    Nc = [int(l) for l in open(fn)]
    tb = brute_N(m, k)
    assert all(Nc[i] == tb.get(i, 0) for i in range(3**n)), "table mismatch"
    print(f"({m},{k}): C table == brute-force layer enumeration over 2^{2*n} orientations")
    c0 = (3**n - 1)//2
    A3 = [sum(3**s for s in range(n) if (a >> s) & 1) for a in range(2**n)]
    T = [[Nc[c0 - A3[a] + A3[b]] for b in range(2**n)] for a in range(2**n)]
    assert all(T[a][b] == T[b][a] for a in range(2**n) for b in range(2**n))
    # the two symmetries separately: T(a,b)=T(~b,~a) and T(a,b)=T(~a,~b)
    full = 2**n - 1
    assert all(T[a][b] == T[full ^ b][full ^ a] == T[full ^ a][full ^ b] for a in range(2**n) for b in range(2**n))
    print("  T symmetric; T(a,b)=T(~b,~a)=T(~a,~b) verified")
    P = T
    for N in range(2, Nmax+1):
        P = matmul(P, T)
        print(f"  tr(T^{N}) = Z({m},{k},{N}) = {sum(P[i][i] for i in range(2**n))}")

if __name__ == "__main__":
    main(int(sys.argv[1]), int(sys.argv[2]), sys.argv[3], int(sys.argv[4]))
