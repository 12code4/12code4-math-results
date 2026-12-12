"""Lattice geometry for the Fable referee scripts.  Written from the .lat format description in the
header of bridges_per.c only ("N C", then per class "px py deg dx dy ..."; vertices (px + N m, py + N n);
class = position mod N).  Nothing is imported from the code under review.
"""


class Lattice:
    def __init__(self, path):
        tok = open(path).read().split()
        it = iter(tok)
        self.N, self.C = int(next(it)), int(next(it))
        self.pos, self.edges = [], []
        for _ in range(self.C):
            px, py, d = int(next(it)), int(next(it)), int(next(it))
            self.pos.append((px, py))
            self.edges.append([(int(next(it)), int(next(it))) for _ in range(d)])
        self.cls = {}
        for c, p in enumerate(self.pos):
            assert 0 <= p[0] < self.N and 0 <= p[1] < self.N and p not in self.cls
            self.cls[p] = c
        for c in range(self.C):                      # symmetric edge lists
            for d in self.edges[c]:
                w = (self.pos[c][0] + d[0], self.pos[c][1] + d[1])
                c2 = self.clsof(w)
                assert c2 is not None and (-d[0], -d[1]) in self.edges[c2], ('asymmetric edge', c, d)

    def clsof(self, v):
        return self.cls.get((v[0] % self.N, v[1] % self.N))

    def nbrs(self, v):
        return [(v[0] + dx, v[1] + dy) for dx, dy in self.edges[self.clsof(v)]]


class Height:
    """h(v) = a x + b y + off[class(v)]."""

    def __init__(self, lat, a, b, off=None):
        self.lat, self.a, self.b = lat, a, b
        self.off = list(off) if off else [0] * lat.C
        assert (a, b) != (0, 0) and len(self.off) == lat.C

    def __call__(self, v):
        return self.a * v[0] + self.b * v[1] + self.off[self.lat.clsof(v)]


def parse_off(s, C):
    if s in (None, '', '-'):
        return [0] * C
    return [int(t) for t in s.split(',')]
