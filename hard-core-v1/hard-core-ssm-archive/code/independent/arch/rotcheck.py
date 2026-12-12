#!/usr/bin/env python3
"""Independent checker (2026-12-04): rotation system of a periodic .lat embedding.
The .lat file (problems/saw/src/lattices) gives vertex classes at integer points mod N and
edge displacements.  The rotation at each class is taken as the counter-clockwise order of the
displacement vectors (atan2 in the integer picture).  This is only a candidate: the integer
picture is a deformation of the true tiling.  It is CERTIFIED to be a planar (torus-cellular)
rotation system with the right faces by:
  (1) face tracing on the quotient torus Z^2/NZ^2: V - E + F = 0 (genus 1, cellular);
  (2) every face boundary has total displacement 0 (faces lift to closed cycles in the plane);
  (3) the cyclic sequence of face sizes at every vertex equals the vertex type (e.g. 3.4.6.4)
      up to rotation and reflection (on 4.6.12 both orientations occur, as they must);
  (4) each face's lift is a simple cycle (no repeated vertex in the plane).
Usage: rotcheck.py FILE.lat [vertex-type like 3.4.6.4]
Prints, per class, the edge indices in ccw order."""
import sys, math

def load(fn):
    t = open(fn).read().split()
    it = iter(map(int, t))
    N, V = next(it), next(it)
    cls = []
    for _ in range(V):
        x, y, d = next(it), next(it), next(it)
        e = [(next(it), next(it)) for _ in range(d)]
        cls.append(((x % N, y % N), e))
    return N, cls

def main():
    fn = sys.argv[1]; vt = sys.argv[2] if len(sys.argv) > 2 else None
    N, cls = load(fn)
    cid = {c[0]: i for i, c in enumerate(cls)}
    V = len(cls)
    nbc, rev, rot, rpos = [], [], [], []
    for c, (p, e) in enumerate(cls):
        nb = []; rv = []
        for (dx, dy) in e:
            q = ((p[0] + dx) % N, (p[1] + dy) % N)
            nc = cid[q]; nb.append(nc)
            r = [k for k, f in enumerate(cls[nc][1]) if f == (-dx, -dy)]
            assert len(r) == 1, "asymmetric edge list"
            rv.append(r[0])
        nbc.append(nb); rev.append(rv)
        order = sorted(range(len(e)), key=lambda k: math.atan2(e[k][1], e[k][0]))
        ang = [math.atan2(e[k][1], e[k][0]) for k in order]
        assert len(set(ang)) == len(ang), "two edges in the same direction"
        rot.append(order); rp = [0] * len(e)
        for i, k in enumerate(order): rp[k] = i
        rpos.append(rp)
    E2 = sum(len(c[1]) for c in cls)
    # face tracing: dart (c,k) -> at nc, previous edge before rev in ccw order (face on the left)
    seen = set(); faces = []
    for c in range(V):
        for k in range(len(cls[c][1])):
            if (c, k) in seen: continue
            f = []; cc, kk = c, k
            while (cc, kk) not in seen:
                seen.add((cc, kk)); f.append((cc, kk))
                nc, r = nbc[cc][kk], rev[cc][kk]
                d = len(cls[nc][1])
                kk = rot[nc][(rpos[nc][r] - 1) % d]; cc = nc
            assert (cc, kk) == (c, k)
            faces.append(f)
    F = len(faces); E = E2 // 2
    chi = V - E + F
    ok = chi == 0
    sizes_at = {c: [] for c in range(V)}
    face_of = {}
    for fi, f in enumerate(faces):
        sx = sum(cls[c][1][k][0] for c, k in f); sy = sum(cls[c][1][k][1] for c, k in f)
        if (sx, sy) != (0, 0): ok = False; print("face with nonzero displacement", f)
        # simplicity of the lift
        x = y = 0; pts = set()
        for c, k in f:
            if (x, y) in pts: ok = False; print("non-simple face", f)
            pts.add((x, y)); x += cls[c][1][k][0]; y += cls[c][1][k][1]
        for c, k in f: face_of[(c, k)] = len(f)
    # vertex type: going ccw around class c, the face between edge k and the next ccw edge is
    # the face of the dart arriving... use the face to the left of dart (c, k) = face between k and next-ccw edge
    types = set()
    for c in range(V):
        seq = [face_of[(c, k)] for k in rot[c]]
        types.add(tuple(seq))
        print(f"class {c} at {cls[c][0]} deg {len(cls[c][1])}: ccw edge order {rot[c]}, face sizes ccw {seq}")
    def canon(s):
        s = list(s); return min(tuple(s[i:] + s[:i]) for i in range(len(s)))
    ctypes = {canon(s) for s in types}
    print(f"V={V} E={E} F={F} chi={chi}; vertex types (canonical rotation) {ctypes}")
    if vt:
        want = canon([int(a) for a in vt.split('.')])
        want_m = canon(list(reversed([int(a) for a in vt.split('.')])))
        if not ctypes <= {want, want_m}: ok = False; print("vertex type mismatch, want", want)
        elif want != want_m: print("orientation: classes with type as named:", sum(1 for s in types if canon(s) == want), "of", len(types), "distinct sequences; others mirrored")
    print("ROTCHECK", "PASS" if ok else "FAIL")
    return 0 if ok else 1

if __name__ == "__main__":
    sys.exit(main())
