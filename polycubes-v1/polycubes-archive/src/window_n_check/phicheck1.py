"""Cross-check of n1gram's Phi (key-based child types + 2x2 product formula) against a raw
evaluation: for a type T, enumerate all child-set sequences (S_0..S_{m-1}), build the explicit
node list (u, its children, their children in BFS order) and compute every child's type with
brute1.allowed_mask (explicit coordinates, the type-free code).  Float, random U."""
import sys, itertools, random
import numpy as np
from n1gram import N1, Structure, submasks, bits
import brute1

d = int(sys.argv[1]); nsample = int(sys.argv[2]); cap = int(sys.argv[3]) if len(sys.argv) > 3 else 20000
G = N1(d); St = Structure(G)
D, vec = brute1.setup(d)
rng = np.random.default_rng(3)
U = rng.uniform(0.05, 0.3, St.nt)
Phi = St.phi(U)
origin = tuple([0] * d)


def raw_phi(T):
    K, A = T
    ks = bits(K)
    tot = 0.0
    for Ss in itertools.product(*[submasks(a) for a in A]):
        nodes = [[origin, None, None, []]]
        for k in ks:
            nodes.append([brute1.add(origin, vec[k]), 0, k, []]); nodes[0][3].append(len(nodes) - 1)
        for i, S in enumerate(Ss):
            p = 1 + i
            for s in range(D):
                if (S >> s) & 1:
                    nodes.append([brute1.add(nodes[p][0], vec[s]), p, s, []]); nodes[p][3].append(len(nodes) - 1)
        w = 1.0
        for i, S in enumerate(Ss):
            p = 1 + i
            al = tuple(brute1.allowed_mask(nodes, c, D, vec) for c in nodes[p][3])
            ct = (S, al)
            j = St.index.get(ct)
            if j is None:
                raise SystemExit(f"raw child type {ct} of {T} not in closure!")
            w *= U[j]
        tot += w
    return tot


cand = [t for t, T in enumerate(St.order) if 0 < np.prod([2 ** bin(a).count('1') for a in T[1]]) <= cap]
random.seed(5)
ids = random.sample(cand, min(nsample, len(cand)))
worst = 0.0
for t in ids:
    r = raw_phi(St.order[t])
    worst = max(worst, abs(r - Phi[t]) / r)
print(f"d={d}: raw explicit-geometry Phi vs n1gram Phi on {len(ids)} types (of {len(cand)} with <= {cap} child-set sequences, "
      f"{St.nt} total), random U: max rel diff {worst:.2e}", flush=True)
