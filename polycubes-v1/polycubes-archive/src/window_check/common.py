"""Shared geometry for the independent window-grammar check.

Directions D = (+e1, -e1, +e2, -e2, ..., +ed, -ed); index i <-> axis i//2, sign + iff i even.
"""


def dirs(d):
    out = []
    for a in range(d):
        for s in (1, -1):
            v = [0] * d
            v[a] = s
            out.append(tuple(v))
    return out


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def neg_index(i):
    return i ^ 1


def window_allowed(d, x, P):
    """Directions z (indices) with x+z not in P and not adjacent to a cell of P."""
    D = dirs(d)
    blocked = set(P)
    for p in P:
        for z in D:
            blocked.add(add(p, z))
    return [i for i, z in enumerate(D) if add(x, z) not in blocked]
