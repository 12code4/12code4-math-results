"""Machine-3 referee (2026-11-26): 3^4.6 from TRUE geometry, run through referee_arch.py's own automaton.
Snub hexagonal = triangular lattice (unit edges) minus the index-7 sublattice spanned by 2t1+t2 and
-t1+3t2 (a perfect code: every kept vertex has exactly one deleted neighbour, so degree 5 and vertex
type 3.3.3.3.6).  Also: SAW counts c_n from each own class vs the .lat file's classes (multisets).
Usage: python geom_33336.py K POLICY DMAX VALN"""
import math, os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import referee_arch as ra

t1, t2 = (1.0, 0.0), (0.5, math.sqrt(3) / 2)
lin = lambda a, b: (a * t1[0] + b * t2[0], a * t1[1] + b * t2[1])
A1, A2 = lin(2, 1), lin(-1, 3)
OFF = [lin(*p) for p in [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)]]
_old = ra.geometry
ra.geometry = lambda name: (A1, A2, OFF) if name == '33336' else _old(name)

def saw_counts_own(nmax):
    L = ra.Lattice('33336'); out = []
    for s in sorted(L.nbr):
        cnt = [0] * (nmax + 1)
        def bf(path, n):
            cnt[n] += 1
            if n == nmax: return
            u = path[-1]
            for (i, j, t) in L.nbr[u[2]]:
                w = (u[0] + i, u[1] + j, t)
                if w not in path:
                    path.append(w); bf(path, n + 1); path.pop()
        bf([(0, 0, s)], 0); out.append(tuple(cnt[1:]))
    return L, out

if __name__ == '__main__':
    K, P, D, VALN = map(int, sys.argv[1:5])
    L, own = saw_counts_own(VALN)
    print('own degrees', sorted(len(v) for v in L.nbr.values()), 'vertex types', L.selfcheck)
    print('own c_n per class', own)
    ra.run_auto('33336', K, P, D, 0)
