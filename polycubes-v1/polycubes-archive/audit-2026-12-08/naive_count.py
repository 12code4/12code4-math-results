"""Audit: naive translation-normalised growth count of fixed polycubes (cross-check of brute.py)."""
import sys
d, N = int(sys.argv[1]), int(sys.argv[2])
units = []
for i in range(d):
    for s in (1, -1):
        v = [0]*d; v[i] = s; units.append(tuple(v))
def norm(cells):
    m = [min(c[i] for c in cells) for i in range(d)]
    return frozenset(tuple(c[i]-m[i] for i in range(d)) for c in cells)
level = {norm([tuple([0]*d)])}
out = [1]
for n in range(2, N+1):
    new = set()
    for P in level:
        for c in P:
            for u in units:
                nb = tuple(a+b for a, b in zip(c, u))
                if nb not in P:
                    new.add(norm(P | {nb}))
    level = new; out.append(len(level))
print(f"naive d={d}: {out}")
