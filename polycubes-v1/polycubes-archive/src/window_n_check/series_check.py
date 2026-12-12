import sys, time, numpy as np
from ngram import NGrammar, to_np, eval_series
d = int(sys.argv[1]); N = int(sys.argv[2])
t0 = time.time()
G = NGrammar(d)
roots = G.root_types()
order, index = G.closure(roots)
print(f"d={d}: types={len(order)} closure {time.time()-t0:.1f}s", flush=True)
dag = to_np(G.build_dag(order, index), np)
ne = sum(len(v[0]) for v in dag['layers'].values())
print(f"dag nodes={dag['nnodes']} edges={ne} {time.time()-t0:.1f}s", flush=True)
nt = len(order)
U = np.zeros((nt, N + 1), dtype=object); U[:, :] = 0
for h in range(N):
    Phi = eval_series(dag, U, N, np)
    Unew = np.zeros((nt, N + 1), dtype=object); Unew[:, :] = 0
    Unew[:, 1:] = Phi[:, :N]
    U = Unew
rid = [index[T] for T in roots]
tot = [0] * (N + 1)
for r in rid:
    for n in range(N + 1):
        tot[n] += U[r, n]
print(f"d={d} series a_N(n), n=1..{N}:", tot[1:], f"{time.time()-t0:.1f}s")
