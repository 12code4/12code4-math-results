"""Referee 4.6.12 W = 35 (machine 3, 2026-11-28): affine automorphisms of a .lat lattice that preserve the height.
Written from scratch.  A .lat file: "N C", then per class "px py deg dx1 dy1 ...": vertices (px + N m, py + N n),
class = position mod N, edges v -> v + d.  We search the maps phi(p) = A p + b (A integer 2x2, |a_ij| <= 3, b in
[0, N)^2) that map the vertex set onto itself and the edge set onto itself, and record how phi acts on the height
h = HA x + HB y: h(phi p) = h(p) + c (height-preserving) or h(phi p) = -h(p) + c (height-reversing).
Usage: python3 latsym.py LATFILE HA HB"""
import itertools, sys


def read_lat(fn):
    t = open(fn).read().split()
    N, C = int(t[0]), int(t[1]); k = 2
    cls = []
    for _ in range(C):
        px, py, d = int(t[k]), int(t[k + 1]), int(t[k + 2]); k += 3
        nb = [(int(t[k + 2 * e]), int(t[k + 2 * e + 1])) for e in range(d)]; k += 2 * d
        cls.append(((px, py), nb))
    return N, cls


def main():
    fn, HA, HB = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    N, cls = read_lat(fn)
    pos = {p: c for c, (p, _) in enumerate(cls)}
    # symmetric edge lists
    for c, (p, nb) in enumerate(cls):
        for d in nb:
            q = ((p[0] + d[0]) % N, (p[1] + d[1]) % N)
            assert q in pos, ('edge to a non-vertex', c, d)
            assert (-d[0], -d[1]) in cls[pos[q]][1], ('edge not symmetric', c, d)
    print(f'# {fn}: N={N}, C={len(cls)}, edge lists symmetric; height h = {HA}x + {HB}y')
    for c, (p, nb) in enumerate(cls):
        hs = sorted(HA * d[0] + HB * d[1] for d in nb)
        print(f'#   class {c:2d} at {p}, h mod {N} = {(HA * p[0] + HB * p[1]) % N}, neighbour height steps {hs}'
              + ('   <- no up-neighbour: no bridge starts here' if max(hs) <= 0 else ''))
    found = []
    R = range(-3, 4)
    for a, b, c_, d in itertools.product(R, R, R, R):
        if a * d - b * c_ not in (1, -1):
            continue
        # height action: h(Ap) = (HA a + HB c) x + (HA b + HB d) y
        hx, hy = HA * a + HB * c_, HA * b + HB * d
        if (hx, hy) == (HA, HB):
            sgn = +1
        elif (hx, hy) == (-HA, -HB):
            sgn = -1
        else:
            continue
        for bx, by in itertools.product(range(N), range(N)):
            perm = {}
            ok = True
            for ci, (p, nb) in enumerate(cls):
                q = ((a * p[0] + b * p[1] + bx) % N, (c_ * p[0] + d * p[1] + by) % N)
                if q not in pos:
                    ok = False; break
                cj = pos[q]
                img = sorted((a * e[0] + b * e[1], c_ * e[0] + d * e[1]) for e in nb)
                if img != sorted(cls[cj][1]):
                    ok = False; break
                perm[ci] = cj
            if ok and len(set(perm.values())) == len(cls):
                found.append((sgn, (a, b, c_, d), (bx, by), perm))
    for sgn, A, b, perm in found:
        cyc = ' '.join(f'{i}->{perm[i]}' for i in range(len(cls)) if perm[i] != i) or 'identity'
        print(f'{"PRESERVES" if sgn > 0 else "REVERSES "} h: A={A} b={b}: {cyc}')
    print(f'# {len(found)} maps')


if __name__ == '__main__':
    main()
