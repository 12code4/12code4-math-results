"""Lattices as triangular lattice T minus a periodic set of edges/vertices (Claude, 2026-12-07).

T is drawn on Z^2 with edges e1 = (1,0), e2 = (0,1) and the anti-diagonal (1,0)-(0,1).
Hyperedges (BR's labelled triangular hyperlattice) are the cells {A=v, B=v+e1, C=v+e2};
each T-edge lies in exactly one cell: AB = horizontal, AC = vertical, BC = anti-diagonal.
A pattern is a function keep(i, j) -> (kAB, kAC, kBC) in {0,1}^3 saying which of the cell's
three T-edges are present in the lattice, periodic with period (PX, PY).
"""

def et_keep(i, j):          # (3^3,4^2) elongated triangular: diagonals in odd rows only
    return (1, 1, 1 if j % 2 else 0)
ET = dict(name="3^3.4^2", keep=et_keep, PX=1, PY=2)

def deleted_vertex_keep(removed):
    """T minus a vertex set `removed(x, y) -> bool`."""
    def keep(i, j):
        A, B, C = (i, j), (i + 1, j), (i, j + 1)
        rA, rB, rC = removed(*A), removed(*B), removed(*C)
        return (int(not (rA or rB)), int(not (rA or rC)), int(not (rB or rC)))
    return keep

def sh_removed(x, y):       # index-7 sublattice spanned by (2,1) and (-1,3): 3x + y = 0 mod 7
    return (3 * x + y) % 7 == 0
SH = dict(name="3^4.6", keep=deleted_vertex_keep(sh_removed), PX=7, PY=7, removed=sh_removed)


# ---------------------------------------------------------------- vertex configurations
def triangles_at(x, y):
    """The 6 triangles of T around (x,y) in ccw order, each as a frozenset of 3 vertices,
    with the edge between consecutive triangles (an edge at (x,y))."""
    nb = [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)]   # ccw (in the 60-degree picture)
    tri = []
    for k in range(6):
        a, b = nb[k], nb[(k + 1) % 6]
        tri.append(frozenset([(x, y), (x + a[0], y + a[1]), (x + b[0], y + b[1])]))
    edges = [frozenset([(x, y), (x + d[0], y + d[1])]) for d in nb]  # edge k separates tri[k-1], tri[k]
    return tri, edges

def edge_kept(pat, u, v):
    """Is the T-edge uv present in the lattice?  Locate its cell."""
    (x1, y1), (x2, y2) = sorted([u, v])
    dx, dy = x2 - x1, y2 - y1
    if (dx, dy) == (1, 0): return pat["keep"](x1, y1)[0]
    if (dx, dy) == (0, 1): return pat["keep"](x1, y1)[1]
    if (dx, dy) == (1, -1): return pat["keep"](x1, y2)[2]     # cell A=(x1,y2): B=(x1+1,y2), C=(x1,y2+1)
    raise ValueError((u, v))

def vertex_config(pat, x, y):
    """Cyclic face sizes at (x,y), or None if the vertex is isolated/removed."""
    tri, edges = triangles_at(x, y)
    if not any(edge_kept(pat, *tuple(e)) for e in edges):
        return None
    faces = []        # group consecutive triangles across deleted edges at (x,y)
    start = next(k for k in range(6) if edge_kept(pat, *tuple(edges[k])))
    cur = []
    for t in range(6):
        k = (start + t) % 6
        if t > 0 and edge_kept(pat, *tuple(edges[k])):
            faces.append(cur); cur = []
        cur.append(k)
    faces.append(cur)
    sizes = []
    for f in faces:
        sizes.append(face_size(pat, tri[f[0]]))
    return tuple(sizes)

def face_size(pat, t0):
    """Number of kept edges on the boundary of the face containing triangle t0 (flood fill)."""
    seen = {t0}; stack = [t0]; bd = set()
    while stack:
        t = stack.pop()
        vs = sorted(t)
        for i in range(3):
            for j in range(i + 1, 3):
                e = frozenset([vs[i], vs[j]])
                if edge_kept(pat, vs[i], vs[j]):
                    bd.add(e)
                else:
                    other = other_triangle(t, e)
                    if other not in seen:
                        seen.add(other); stack.append(other)
                        if len(seen) > 60: return 99
    return len(bd)

def other_triangle(t, e):
    (a, b) = sorted(e); c = next(iter(t - e))
    # reflect c across edge ab: d = a + b - c
    d = (a[0] + b[0] - c[0], a[1] + b[1] - c[1])
    return frozenset([a, b, d])

def canon_cycle(c):
    rots = [c[i:] + c[:i] for i in range(len(c))]
    rots += [tuple(reversed(r)) for r in rots]
    return min(rots)
