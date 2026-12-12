#!/usr/bin/env python3
"""referee4: independent kagome geometry, embedding check and free-walk brute force.
Kagome built from scratch: triangular lattice points P(a,b) = a*(1,0) + b*(1/2, sqrt3/2) with (a,b) not both
even; edges = Euclidean distance 1.  Rotation = ccw order of true Euclidean angles.  Compared to kagome36.lat."""
import math, sys
from collections import defaultdict

R3 = math.sqrt(3)
def pos(a, b): return (a + 0.5 * b, 0.5 * R3 * b)
def isv(a, b): return not (a % 2 == 0 and b % 2 == 0)
TRI = [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)]
def nbrs(a, b): return [(a + dx, b + dy) for dx, dy in TRI if isv(a + dx, b + dy)]
def ang(v, w):
    p, q = pos(*v), pos(*w); return math.atan2(q[1] - p[1], q[0] - p[0])
def rot(v):  # neighbours in ccw order (by true angle)
    return sorted(nbrs(*v), key=lambda w: ang(v, w))

def check_lat(fn):
    with open(fn) as f: tok = f.read().split()
    N, V = int(tok[0]), int(tok[1]); i = 2; lat = {}
    for _ in range(V):
        x, y, d = int(tok[i]), int(tok[i + 1]), int(tok[i + 2]); i += 3
        e = [(int(tok[i + 2 * k]), int(tok[i + 2 * k + 1])) for k in range(d)]; i += 2 * d
        lat[(x % N, y % N)] = e
    ok = True
    for (x, y), e in lat.items():
        mine = sorted((w[0] - x, w[1] - y) for w in nbrs(x, y))
        if sorted(e) != mine: ok = False; print("edge mismatch at", (x, y), sorted(e), mine)
    classes = sorted({(a % 2, b % 2) for a in range(2) for b in range(2) if isv(a, b)})
    if sorted(lat) != classes: ok = False; print("class mismatch", sorted(lat), classes)
    # .lat coordinates (sheared Z^2) vs true geometry: same cyclic order? (linear map x->(x+y/2, sqrt3 y/2), det>0)
    for (x, y), e in lat.items():
        raw = sorted(e, key=lambda d: math.atan2(d[1], d[0]))
        tru = [(w[0] - x, w[1] - y) for w in rot((x, y))]
        k = tru.index(raw[0]); tru = tru[k:] + tru[:k]
        if raw != tru: ok = False; print("cyclic order differs at", (x, y), raw, tru)
    print("lat file vs independent kagome (edges, classes, ccw cyclic order):", "OK" if ok else "MISMATCH")
    return ok

def euler_torus(m):
    """trace faces of the rotation system on the 2m x 2m torus; return V,E,F and face-size histogram"""
    L = 2 * m
    verts = [(a, b) for a in range(L) for b in range(L) if isv(a, b)]
    def red(v): return (v[0] % L, v[1] % L)
    R = {v: [ (w[0]-v[0], w[1]-v[1]) for w in rot(v)] for v in verts}
    darts = {(v, d) for v in verts for d in R[v]}
    seen = set(); faces = defaultdict(int)
    for dart in sorted(darts):
        if dart in seen: continue
        n = 0; cur = dart
        while cur not in seen:
            seen.add(cur); n += 1
            v, d = cur; w = red((v[0] + d[0], v[1] + d[1])); back = (-d[0], -d[1])
            rw = R[w]; k = rw.index(back)
            cur = (w, rw[(k - 1) % len(rw)])   # face to the left: next edge clockwise from back edge
        faces[n] += 1
    V = len(verts); E = len(darts) // 2; F = sum(faces.values())
    return V, E, F, dict(faces)

def brute(rank, N, start):
    """free-walk counts n = 0..N from start, rule of draft.tex Sec. 6 as I read it"""
    cnt = [0] * (N + 1)
    walk = [start]; idx = {start: 0}
    rk = [None] + [int(c) for c in rank]
    def rank_at(i, w):  # rank at v_i (i>=1) of neighbour w
        v = walk[i]; r = rot(v); b = r.index(walk[i - 1]); p = (r.index(w) - b) % len(r)
        assert p != 0
        return rk[p]
    def rec(n):
        cnt[n] += 1
        if n == N: return
        for w in nbrs(*walk[n]):
            if w in idx: continue
            bad = False
            for z in nbrs(*w):
                i = idx.get(z)
                if i is not None and 1 <= i <= n - 1 and rank_at(i, walk[i + 1]) < rank_at(i, w):
                    bad = True; break
            if bad: continue
            walk.append(w); idx[w] = n + 1
            rec(n + 1)
            walk.pop(); del idx[w]
    rec(0)
    return cnt

if __name__ == '__main__':
    check_lat(sys.argv[1])
    for m in (2, 3, 5):
        V, E, F, h = euler_torus(m)
        print(f"torus {2*m}x{2*m}: V={V} E={E} F={F} V-E+F={V-E+F} face sizes {h}")
    N = int(sys.argv[2]); rs = sys.argv[3] if len(sys.argv) > 3 else '021'
    for c in [(1, 0), (0, 1), (1, 1)]:
        print(f"brute {rs} from class {c} n=0..{N}:", ' '.join(map(str, brute(rs, N, c))))
