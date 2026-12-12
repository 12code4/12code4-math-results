"""Recover (X, D) labels from geometry and check the author's square/unit description."""
import math
from collections import defaultdict
from geom import build, centre, D_corners, U_corners, emb, L

def H_neighbours_of_face(i, j):
    """H-vertices around face D(i,j): its 3 corners (points) and the 3 up triangles sharing an edge."""
    pts = D_corners(i, j)
    Us = []
    for a in range(i - 1, i + 2):
        for b in range(j - 1, j + 2):
            if len(set(U_corners(a, b)) & set(pts)) == 2:
                Us.append((a, b))
    assert len(Us) == 3, Us
    return [("B", p) for p in pts] + [("A", u) for u in Us]

def Xpos(X):
    t, c = X
    if t == "B":
        return emb(*c)
    return centre(U_corners(*c))

def label_all(verts, hexof):
    lab = {}
    for v, ((i, j), k) in hexof.items():
        cx, cy = centre(D_corners(i, j))
        a = math.radians(30 + 60 * k)
        best = None
        for X in H_neighbours_of_face(i, j):
            x, y = Xpos(X)
            ang = math.atan2(y - cy, x - cx)
            d = abs((ang - a + math.pi) % (2 * math.pi) - math.pi)
            if best is None or d < best[0]:
                best = (d, X)
        assert best[0] < 1e-9, best
        lab[v] = (best[1], (i, j))
    return lab

def trace_faces(verts, adj):
    def ns(u):
        return sorted(adj[u], key=lambda w: math.atan2(verts[w][1] - verts[u][1], verts[w][0] - verts[u][0]))
    nsorted = {u: ns(u) for u in adj}
    seen = set()
    faces = []
    for v in adj:
        for w in adj[v]:
            if (v, w) in seen:
                continue
            cyc = []
            a, b = v, w
            ok = True
            while (a, b) not in seen:
                seen.add((a, b)); cyc.append(a)
                nb = nsorted[b]
                c = nb[(nb.index(a) - 1) % len(nb)]
                a, b = b, c
                if len(cyc) > 12:
                    ok = False; break
            if ok and (a, b) == (v, w):
                faces.append(cyc)
    return faces

if __name__ == "__main__":
    R = 7
    verts, edges, hexof, _ = build(R)
    adj = defaultdict(set)
    for a, b in edges:
        adj[a].add(b); adj[b].add(a)
    lab = label_all(verts, hexof)
    inv = {lab[v]: v for v in lab}
    assert len(inv) == len(lab)
    faces = trace_faces(verts, adj)
    def interior(v, m=2):
        i, j = lab[v][1]
        return max(abs(i), abs(j)) <= R - m
    nt = ns = nh = 0
    # triangles: all 3 vertices share X
    for f in faces:
        if not all(interior(v) for v in f):
            continue
        if len(f) == 3:
            nt += 1
            assert len({lab[v][0] for v in f}) == 1
            assert len({lab[v][1] for v in f}) == 3
        elif len(f) == 6:
            nh += 1
            assert len({lab[v][1] for v in f}) == 1
        elif len(f) == 4:
            ns += 1
            Xs = sorted({lab[v][0] for v in f})
            Ds = sorted({lab[v][1] for v in f})
            assert len(Xs) == 2 and len(Ds) == 2
            (ta, U), (tb, z) = Xs
            assert ta == "A" and tb == "B"
            assert z in U_corners(*U)
            # D1, D2 = the two down triangles sharing an edge with U and containing z
            want = sorted((a, b) for a in range(U[0] - 1, U[0] + 2) for b in range(U[1] - 1, U[1] + 2)
                          if len(set(D_corners(a, b)) & set(U_corners(*U))) == 2 and z in D_corners(a, b))
            assert Ds == want, (Ds, want)
            # edges of square: A-side, B-side, 2 rungs; and nothing diagonal
            A1, A2 = inv[(("A", U), want[0])], inv[(("A", U), want[1])]
            B1, B2 = inv[(("B", z), want[0])], inv[(("B", z), want[1])]
            for e in [(A1, A2), (B1, B2), (A1, B1), (A2, B2)]:
                assert tuple(sorted(e)) in edges
            for e in [(A1, B2), (A2, B1)]:
                assert tuple(sorted(e)) not in edges
        else:
            raise SystemExit("unexpected face size %d" % len(f))
    print("interior faces: triangles", nt, "squares", ns, "hexagons", nh, "-> author square description OK")
    # units: for each point z, edges of its triangle + the 3 squares (U,z)
    E = {tuple(sorted(e)) for e in edges}
    unit_of_edge = defaultdict(list)
    zs = {lab[v][0][1] for v in lab if lab[v][0][0] == "B"}
    unit_edges = {}
    for z in zs:
        es = set()
        trivs = [v for v in lab if lab[v][0] == ("B", z)]
        for a in trivs:
            for b in trivs:
                if a < b and (a, b) in E:
                    es.add((a, b))
        for U in [(z[0], z[1]), (z[0] - 1, z[1]), (z[0], z[1] - 1)]:
            for a in [v for v in lab if lab[v][0] == ("A", U)] + trivs:
                for b in [v for v in lab if lab[v][0] == ("A", U)] + trivs:
                    if a < b and (a, b) in E:
                        # keep only A-sides belonging to square (U,z) and rungs to z's triangle
                        la, lb = lab[a], lab[b]
                        if la[0][0] == "A" and lb[0][0] == "A":
                            # A-side of square (U,z): both D's contain z
                            if z in D_corners(*la[1]) and z in D_corners(*lb[1]):
                                es.add((a, b))
                        elif la[0][0] != lb[0][0]:
                            es.add((a, b))
        unit_edges[z] = es
        for e in es:
            unit_of_edge[e].append(z)
    # check in the interior
    def e_int(e, m=3):
        return interior(e[0], m) and interior(e[1], m)
    bad = 0
    cntA = defaultdict(set)
    for z, es in unit_edges.items():
        if max(abs(z[0]), abs(z[1])) <= R - 4:
            assert len(es) == 12, (z, len(es))
            vs = {v for e in es for v in e}
            assert len(vs) == 9
            for v in vs:
                if lab[v][0][0] == "A":
                    cntA[v].add(z)
                else:
                    assert lab[v][0] == ("B", z)
    for e in E:
        if e_int(e, 4):
            if len(unit_of_edge[e]) != 1:
                bad += 1
    print("units: every interior unit has 12 edges, 9 vertices (6 A-corners, 3 B-corners of its own triangle)")
    print("interior edges not in exactly one unit:", bad)
    deep = [v for v in cntA if interior(v, 6)]
    print("A-corners (deep interior) lying in exactly 2 units:", sum(len(cntA[v]) == 2 for v in deep), "of", len(deep))
