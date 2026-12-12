"""Check every (or a random sample of) child-type transition (T, i, b, S) of n1gram against
brute1.allowed_mask on an explicit node list: u at the origin with children e_{k_j}; the
previous sibling c_{i-1} gets child set {k_i} if b = 1, else none; c_i gets S."""
import sys, random, time
import numpy as np
from n1gram import N1, Structure, bits
import brute1

d = int(sys.argv[1]); frac = float(sys.argv[2]) if len(sys.argv) > 2 else 1.0
t0 = time.time()
G = N1(d); St = Structure(G)
D, vec = brute1.setup(d)
origin = tuple([0] * d)
random.seed(11)
checked = bad = 0
for t, T in enumerate(St.order):
    K, A = T
    ks = bits(K)
    for i in range(len(ks)):
        for b in (0, 1):
            kid = St.k0[t, i] if b == 0 else St.k1[t, i]
            if kid < 0:
                assert b == 1 and not (i > 0 and (A[i - 1] >> ks[i]) & 1)
                continue
            lo, hi = St.off[kid], St.off[kid + 1]
            for e in range(lo, hi):
                if frac < 1 and random.random() > frac:
                    continue
                S = int(St.eS[e]); ct = St.order[St.ect[e]]
                nodes = [[origin, None, None, []]]
                for k in ks:
                    nodes.append([vec[k], 0, k, []]); nodes[0][3].append(len(nodes) - 1)
                if b:
                    p = i  # node index of c_{i-1}
                    nodes.append([brute1.add(nodes[p][0], vec[ks[i]]), p, ks[i], []]); nodes[p][3].append(len(nodes) - 1)
                p = 1 + i
                for s in range(D):
                    if (S >> s) & 1:
                        nodes.append([brute1.add(nodes[p][0], vec[s]), p, s, []]); nodes[p][3].append(len(nodes) - 1)
                al = tuple(brute1.allowed_mask(nodes, c, D, vec) for c in nodes[p][3])
                checked += 1
                if (S, al) != ct:
                    bad += 1
                    if bad < 5:
                        print("MISMATCH", T, i, b, S, ct, (S, al))
print(f"d={d}: checked {checked} child-type transitions (T,i,b,S) {'(all)' if frac >= 1 else f'(random fraction {frac})'} "
      f"against explicit-geometry brute1.allowed_mask: {bad} mismatches ({time.time()-t0:.1f}s)", flush=True)
