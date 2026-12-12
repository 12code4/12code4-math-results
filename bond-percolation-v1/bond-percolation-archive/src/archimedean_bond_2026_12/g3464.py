"""(3,4,6,4) with a GENERAL side law: each square side (U, z) of the reference is an arbitrary
law on the 5 partitions of (a1, a2, Z), sides independent.  Generator on the up triangle U =
the 3 sides glued at U's A-corners; BR Cor. 2.3 status from crit = P(Z0Z1Z2) - P(Z0|Z1|Z2).
Side law vector q = (q_sep, q_aa, q_1, q_2, q_all) on the RGS keys
(0,1,2), (0,0,1), (0,1,0), (0,1,1), (0,0,0) over (a1, a2, Z).   (Claude, 2026-12-07)"""
from f3464 import glue, lat_law
KEYS = [(0, 1, 2), (0, 0, 1), (0, 1, 0), (0, 1, 1), (0, 0, 0)]

def side_dict(q):
    return {k: v for k, v in zip(KEYS, q) if v != 0}

def ref_law_q(q):
    sl = side_dict(q)
    return glue([sl] * 3, [[0, 1, "Z"], [2, 3, "Z"], [4, 5, "Z"]], list(range(6)))

def generator_sides():
    """The three sides of the generator on U = up(0,0), as (a1, a2, Z) with a1 < a2 in the
    same sorted order that l3464.square / unit_terminals use (so q_1 and q_2 refer to the same
    corners as in the unit law).  Derived from the geometry, not typed."""
    from l3464 import up, square
    u = (0, 0); out = []
    for k, z in enumerate(up(*u)):
        D1, D2 = square(u, z)
        out.append([("A", u, D1), ("A", u, D2), ("Z", z)])
    return out
SIDES = generator_sides()

def crit_q(q):
    sl = side_dict(q)
    L = glue([sl, sl, sl], SIDES, [s[2] for s in SIDES])
    return L.get((0, 0, 0), 0) - L.get((0, 1, 2), 0)

# ---------------------------------------------------------------- exact versions (Fractions)
def crit_q_exact(q):
    from l3464 import glue_sides
    sl = side_dict(q)
    L = glue_sides([sl, sl, sl], SIDES, [s[2] for s in SIDES])
    return L.get((0, 0, 0), 0) - L.get((0, 1, 2), 0)

def ref_unit_law_q(z, q):
    from l3464 import glue_sides, unit_terminals
    sl = side_dict(q); T = unit_terminals(z)
    return glue_sides([sl] * 3, [[T[0], T[1], "Z"], [T[2], T[3], "Z"], [T[4], T[5], "Z"]], T)

# ------------------------------------------- side laws depending on the corner type (k = 0, 1, 2)
# Unit z: its sides belong to U(i,j), U(i-1,j), U(i,j-1) (l3464.ups_of order), in which z is
# corner 0, 1, 2 of up(u) respectively.  Generator on U: side k (at corner k of up(U)) has law qs[k].
def ref_law_types(qs):
    sls = [side_dict(q) for q in qs]
    return glue(sls, [[0, 1, "Z"], [2, 3, "Z"], [4, 5, "Z"]], list(range(6)))

def crit_types(qs):
    sls = [side_dict(q) for q in qs]
    L = glue(sls, SIDES, [s[2] for s in SIDES])
    return L.get((0, 0, 0), 0) - L.get((0, 1, 2), 0)

def _check_types_order():
    from l3464 import ups_of, up
    for z in [(0, 0), (3, -2)]:
        for k, u in enumerate(ups_of(z)):
            assert up(*u)[k] == z
_check_types_order()
