"""recheck3: load the system produced by build.c and do series / numerics.

Y_v = x * sum_m c_m prod_{u in m} Y_u ; variable 0 is the root.
"""
import sys
from collections import Counter

def load(path):
    mono = Counter()
    nvar = None
    for line in open(path):
        if line.startswith('# cells'):
            nvar = int(line.split('vars=')[1])
        if line.startswith('M '):
            p = [0] + list(map(int, line.split()[1:]))
            lhs, k, rest = p[1], p[2], tuple(sorted(p[3:]))
            assert len(rest) == k
            mono[(lhs, rest)] += 1
    eqs = [[] for _ in range(nvar)]
    for (lhs, rest), c in mono.items():
        eqs[lhs].append((c, rest))
    return nvar, eqs

def series(nvar, eqs, N):
    """coefficients [x^0..x^N] of every Y_v, exact integers."""
    Y = [[0] * (N + 1) for _ in range(nvar)]
    def mul(a, b):
        r = [0] * (N + 1)
        for i, ai in enumerate(a):
            if ai:
                for j in range(N + 1 - i):
                    if b[j]:
                        r[i + j] += ai * b[j]
        return r
    for _ in range(N + 1):
        new = []
        for v in range(nvar):
            acc = [0] * (N + 1)
            for c, rest in eqs[v]:
                p = [1] + [0] * N
                for u in rest:
                    p = mul(p, Y[u])
                for i in range(N):
                    acc[i + 1] += c * p[i]
            new.append(acc)
        Y = new
    return Y

def F(eqs, y):
    return [sum(c * prod(y[u] for u in rest) for c, rest in eq) for eq in eqs]

def prod(it):
    r = 1
    for a in it:
        r = r * a
    return r

if __name__ == '__main__':
    nvar, eqs = load(sys.argv[1])
    print('vars', nvar, 'distinct monomials', sum(len(e) for e in eqs),
          'monomials with multiplicity', sum(c for e in eqs for c, _ in e))
    S = series(nvar, eqs, 11)
    print('root series', S[0][1:])
