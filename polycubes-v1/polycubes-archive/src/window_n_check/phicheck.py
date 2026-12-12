"""Cross-check the merged-state DAG Phi against a raw DP whose state is the literal
cousin sets M_i' (no effect merging), child types from child_type_raw. Float, random U."""
import sys, random, time
import numpy as np
from ngram import submasks
from growth import build
from ngram import NGrammar, eval_float


def phi_raw(G, T, U, index):
    fam = G.family(T)
    ks, A, m = fam['ks'], fam['A'], fam['m']
    states = {tuple([()] * m): 1.0}
    for i in range(m):
        new = {}
        for st, val in states.items():
            Mi = st[0]; rest = st[1:]
            for Ki in submasks(A[i]):
                ct = G.child_type_raw(T, i, Ki, Mi)
                w = U[index[ct]]
                ns = tuple(rest[q] + ((ks[i],) if (Ki >> ks[i + 1 + q]) & 1 else ()) for q in range(len(rest)))
                new[ns] = new.get(ns, 0.0) + val * w
        states = new
    return sum(states.values())


d = int(sys.argv[1]); nsample = int(sys.argv[2]) if len(sys.argv) > 2 else 0
B = build(d); dag = B['dag']; order = B['order']; index = B['index']
G = NGrammar(d)
rng = np.random.default_rng(1)
U = rng.uniform(0.01, 0.2, len(order))
Phi = eval_float(dag, U, np)
ids = list(range(len(order)))
if nsample:
    random.seed(2); ids = random.sample(ids, nsample)
    # include the types with most children
    big = sorted(range(len(order)), key=lambda t: -bin(order[t][0]).count('1'))[:20]
    ids = sorted(set(ids) | set(big))
t0 = time.time(); worst = 0
for t in ids:
    r = phi_raw(G, order[t], U, index)
    worst = max(worst, abs(r - Phi[t]) / max(abs(r), 1e-300))
print(f"d={d}: raw-M DP vs merged DAG Phi on {len(ids)} types, random U: max rel diff {worst:.2e} ({time.time()-t0:.1f}s)")
