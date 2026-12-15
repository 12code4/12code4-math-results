# brute-force T for small 6-regular graphs and compare with tvdp
import numpy as np, itertools, sys, random
from tvdp import tv_mod, vertex_sweep
def brute_f(n, E):
    m = len(E); N = 1 << m
    idx = np.arange(N, dtype=np.int64)
    deg = np.zeros((N, n), dtype=np.int8)
    for j, (a, b) in enumerate(E):
        bit = ((idx >> j) & 1).astype(np.int8)
        deg[:, b] += bit; deg[:, a] += 1-bit     # bit=1: a->b (into b)
    code = np.zeros(N, dtype=np.int64)
    for s in range(n): code = code*7 + deg[:, s]
    u, c = np.unique(code, return_counts=True)
    return dict(zip(u.tolist(), c.tolist()))
def T_full(n, f):
    T = np.zeros((1 << n, 1 << n), dtype=object)
    for b in range(1 << n):
        bb = [(b >> (n-1-s)) & 1 for s in range(n)]
        for a in range(1 << n):
            aa = [(a >> (n-1-s)) & 1 for s in range(n)]
            code = 0
            for s in range(n): code = code*7 + (3 - bb[s] + aa[s])
            T[b, a] = f.get(code, 0)
    return T
p = (1 << 61) - 1
for name, n, steps in [("K7", 7, (1, 2, 3)), ("C8(1,2,3)", 8, (1, 2, 3))]:
    E = [(i, (i+s) % n) for i in range(n) for s in steps]
    f = brute_f(n, E); T = T_full(n, f)
    assert all(T[i, j] == T[j, i] for i in range(1 << n) for j in range(1 << n))
    rnd = random.Random(1)
    V = [rnd.randrange(1, 1 << 60) for _ in range(1 << n)]
    TV = [sum(T[b, a]*V[a] for a in range(1 << n)) for b in range(1 << n)]
    Varr = np.array(V, dtype=np.uint64).reshape((2,)*n)
    order = vertex_sweep(n, E)
    r = tv_mod(n, order, Varr, p).reshape(-1)
    ok = all(int(r[b]) == TV[b] % p for b in range(1 << n))
    # split over a-bits of last two sites
    acc = np.zeros(1 << n, dtype=object)
    for al in itertools.product((0, 1), repeat=2):
        rr = tv_mod(n, order, Varr, p, fixA={n-1: al[0], n-2: al[1]}).reshape(-1)
        acc = acc + np.array([int(x) for x in rr], dtype=object)
    ok2 = all(int(acc[b]) % p == TV[b] % p for b in range(1 << n))
    Tf = np.array(T, dtype=float); ev = np.linalg.eigvalsh(Tf)
    print(name, "dp==brute", ok, "split==brute", ok2, "T(0,0)=", T[0, 0], "rho^(1/n)=", max(abs(ev))**(1/n),
          "tr(T^3)=", sum(T[i, j]*T[j, k]*T[k, i] for i in range(1 << n) for j in range(1 << n) if T[i, j] for k in range(1 << n) if T[j, k]) if n == 7 else "")
