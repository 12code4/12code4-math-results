"""(3,4,6,4) bond: regions of B-units, checker input, reference search.  (Claude, 2026-12-07)
Region = set of B-sites z (Z^2 coords) forming coset reps of a sublattice Lambda (tiling).
Boundary = A-corners whose other unit lies outside the region, in the cyclic order of the
outer face of the region's lattice graph (planar embedding vpos; Euler check)."""
import math, subprocess, os, tempfile
from fractions import Fraction as F
from l3464 import (up, down, ups_of, square, vpos, unit_edges, unit_terminals,
                   lat_unit_law, ref_unit_law, generator_crit)
from region import det, reduce_mod
from front import dec

CIC = "/tmp/cic"

def other_unit(a, z):
    """A-corner a = (A, U, D): its two units are the corners of U lying in D."""
    _, u, d = a
    zs = [w for w in up(*u) if w in down(*d)]
    assert len(zs) == 2 and z in zs
    return zs[0] if zs[1] == z else zs[1]

class Region3464:
    def __init__(self, zs, L):
        self.zs = list(zs); self.L = L
        assert abs(det(L)) == len(self.zs)
        assert len({reduce_mod(z, L) for z in self.zs}) == len(self.zs)
        S = set(self.zs)
        E = set()
        for z in self.zs:
            for a, b in unit_edges(z): E.add(frozenset((a, b)))
        V = sorted({v for e in E for v in e})
        self.V, self.E = V, E
        self.bset = {a for z in self.zs for a in unit_terminals(z) if other_unit(a, z) not in S}
        adj = {v: [] for v in V}
        for e in E:
            a, b = tuple(e); adj[a].append(b); adj[b].append(a)
        order = {v: sorted(adj[v], key=lambda w: math.atan2(vpos(w)[1] - vpos(v)[1], vpos(w)[0] - vpos(v)[0])) for v in V}
        seen, faces = set(), []
        for u in V:
            for v in order[u]:
                if (u, v) in seen: continue
                face, e = [], (u, v)
                while e not in seen:
                    seen.add(e); face.append(e[0])
                    a, b = e; lst = order[b]; k = lst.index(a)
                    e = (b, lst[(k - 1) % len(lst)])
                faces.append(face)
        assert len(V) - len(E) + len(faces) == 2, "embedding not planar / graph not connected"
        def area(f):
            return sum(vpos(f[k])[0] * vpos(f[(k + 1) % len(f)])[1] - vpos(f[(k + 1) % len(f)])[0] * vpos(f[k])[1] for k in range(len(f))) / 2
        outer = min(faces, key=area)
        cyc = [v for v in outer if v in self.bset]
        assert len(cyc) == len(set(cyc)) == len(self.bset), ("boundary not simple", len(cyc), len(self.bset))
        self.boundary = cyc
        self.vid = {v: k for k, v in enumerate(V)}
        self._lat = {}

    def write_input(self, path, p, prm, kind, K=58):
        t, s, y, r = prm
        if p not in self._lat: self._lat = {p: lat_unit_law(self.zs[0], p)}
        with open(path, "w") as f:
            f.write(f"KIND {kind}\nK {K}\nB {len(self.boundary)} " + " ".join(str(self.vid[v]) for v in self.boundary) + "\n")
            f.write(f"U {len(self.zs)}\n")
            for z in self.zs:
                P = lat_unit_law(z, p) ; Q = ref_unit_law(z, t, s, y, r)
                terms = unit_terminals(z)
                f.write(f"T 6 " + " ".join(str(self.vid[v]) for v in terms) + "\n")
                keys = sorted(set(P) | set(Q))
                f.write(f"L {len(keys)}\n")
                for k in keys:
                    f.write(" ".join(map(str, k)) + f" {dec(P.get(k, 0))} {dec(Q.get(k, 0))}\n")

def check(R, p, prm, kind):
    fd, path = tempfile.mkstemp(prefix="r34", suffix=".txt", dir="/tmp/w"); os.close(fd)
    R.write_input(path, p, prm, kind)
    out = subprocess.run([CIC, path], capture_output=True, text=True)
    os.unlink(path)
    if "RESULT" not in out.stdout: raise RuntimeError(out.stdout[-400:] + out.stderr[-400:])
    return "RESULT: VERIFIED" in out.stdout

def solve(prm, idx, kind, den=10**12):
    """Set prm[idx] so that the generator is just off criticality: subcritical (crit<0) for
    lower, supercritical (crit>0) for upper.  crit is increasing in each edge probability."""
    lo, hi = F(0), F(1)
    def c(x):
        q = list(prm); q[idx] = x; return generator_crit(*q)
    if c(lo) > 0 or c(hi) < 0: return None
    for _ in range(45):
        m = (lo + hi) / 2
        if c(m) < 0: lo = m
        else: hi = m
    x = F(math.floor(lo * den), den) if kind == "lower" else F(math.ceil(hi * den), den)
    q = list(prm); q[idx] = x
    cv = generator_crit(*q)
    assert (cv < 0) if kind == "lower" else (cv > 0)
    return tuple(q)

def best_p(R, prm, kind, lo, hi, iters=20):
    lo, hi = F(lo), F(hi)
    for _ in range(iters):
        mid = F(round(float((lo + hi) / 2) * 10**9), 10**9)
        ok = check(R, mid, prm, kind)
        if (kind == "lower") == ok: lo = mid
        else: hi = mid
    return float(lo if kind == "lower" else hi), (lo if kind == "lower" else hi)
