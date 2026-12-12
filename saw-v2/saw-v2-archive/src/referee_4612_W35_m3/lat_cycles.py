#!/usr/bin/env python3
"""Sanity check that a .lat file is the 4.6.12 lattice (referee, machine 3, 2026-11-28): every vertex has degree 3 and
lies on exactly one 4-cycle and one 6-cycle (its square and hexagon faces), and there are 12 vertices per period cell.
Counts simple cycles through each class representative by DFS.  Usage: python3 lat_cycles.py LATFILE [LMAX]"""
import sys
from latsym import read_lat

fn = sys.argv[1]; LMAX = int(sys.argv[2]) if len(sys.argv) > 2 else 8
N, cls = read_lat(fn)
pos = {p: c for c, (p, _) in enumerate(cls)}


def nb(v):
    c = pos[(v[0] % N, v[1] % N)]
    return [(v[0] + d[0], v[1] + d[1]) for d in cls[c][1]]


print(f'# {fn}: N = {N}, {len(cls)} classes, degrees {sorted({len(c[1]) for c in cls})}')
for c, (p, _) in enumerate(cls):
    cnt = [0] * (LMAX + 1)

    def dfs(v, path, seen):
        for w in nb(v):
            if w == p and len(path) >= 3:
                cnt[len(path)] += 1
            elif w not in seen and len(path) < LMAX:
                seen.add(w); path.append(w); dfs(w, path, seen); path.pop(); seen.discard(w)
    dfs(p, [p], {p})
    print(f'class {c:2d}: simple cycles through it by length (each counted in both directions): '
          + ', '.join(f'{L}: {cnt[L] // 2}' for L in range(3, LMAX + 1) if cnt[L]))
