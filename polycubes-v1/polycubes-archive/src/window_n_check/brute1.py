"""N1 variant of brute.py (only the immediately preceding sibling of w contributes a cousin).
Brute force, no types: (i) direct enumeration of N1-grammar trees by simulating BFS;
(ii) fixed polycubes (Redelmeier), canonical BFS trees, N1-rule check (soundness)."""
import sys, time


def setup(d):
    D = 2 * d
    vec = []
    for s in range(D):
        v = [0] * d
        v[s // 2] = 1 if s % 2 == 0 else -1
        vec.append(tuple(v))
    return D, vec


def add(a, b):
    return tuple(p + q for p, q in zip(a, b))


def allowed_mask(nodes, p, D, vec):
    """nodes[i] = [cell, parent, dir, children(list of node ids in dir order)].
    Allowed child directions of node p under the N1-rule; only uses nodes processed before p."""
    FULL = (1 << D) - 1
    cell, par, dr, _ = nodes[p]
    if par is None:
        return FULL
    P = []
    if nodes[par][1] is None:  # child of root
        r = par
        P.append(nodes[r][0])
        for ch in nodes[r][3]:
            if nodes[ch][2] < dr:
                P.append(nodes[ch][0])
    else:
        w = par; v = nodes[w][1]; z = nodes[w][2]
        P.append(nodes[v][0]); P.append(nodes[w][0])
        for ch in nodes[v][3]:
            P.append(nodes[ch][0])
        for ch in nodes[w][3]:
            if nodes[ch][2] < dr:
                P.append(nodes[ch][0])
        # N1: only the sibling of w queued immediately before w
        sibs = nodes[v][3]
        jw = sibs.index(w)
        if jw > 0:
            sib = sibs[jw - 1]
            for gc in nodes[sib][3]:
                if nodes[gc][2] == z:
                    P.append(nodes[gc][0])
    NP = set(P)
    for c in P:
        for e in vec:
            NP.add(add(c, e))
    m = 0
    for s in range(D):
        if add(cell, vec[s]) not in NP:
            m |= 1 << s
    return m


def enum_ngrammar(d, Nmax, collect=False):
    D, vec = setup(d)
    counts = [0] * (Nmax + 1)
    trees = set() if collect else None
    origin = tuple([0] * d)
    nodes = [[origin, None, None, []]]
    masks = []

    def rec(p):
        if p == len(nodes):
            counts[len(nodes)] += 1
            if collect:
                trees.add(tuple(masks))
            return
        A = allowed_mask(nodes, p, D, vec)
        room = Nmax - len(nodes)
        # enumerate submasks of A with popcount <= room
        S = A
        while True:
            if bin(S).count('1') <= room:
                base = len(nodes)
                for s in range(D):
                    if (S >> s) & 1:
                        nodes.append([add(nodes[p][0], vec[s]), p, s, []])
                        nodes[p][3].append(len(nodes) - 1)
                masks.append(S)
                rec(p + 1)
                masks.pop()
                del nodes[base:]
                nodes[p][3] = []
            if S == 0:
                break
            S = (S - 1) & A
    rec(0)
    return counts, trees


def bfs_tree(cells, d, D, vec):
    cs = set(cells)
    root = min(cells)
    nodes = [[root, None, None, []]]
    seen = {root}
    q = 0
    while q < len(nodes):
        u = nodes[q][0]
        for s in range(D):
            y = add(u, vec[s])
            if y in cs and y not in seen:
                seen.add(y)
                nodes.append([y, q, s, []])
                nodes[q][3].append(len(nodes) - 1)
        q += 1
    assert len(nodes) == len(cells)
    return nodes


def polycubes(d, Nmax, visit):
    D, vec = setup(d)
    origin = tuple([0] * d)
    counts = [0] * (Nmax + 1)
    poly = []
    seen = {origin}

    def rec(untried):
        untried = list(untried)
        while untried:
            c = untried.pop()
            poly.append(c)
            counts[len(poly)] += 1
            visit(poly)
            if len(poly) < Nmax:
                new = []
                for e in vec:
                    y = add(c, e)
                    if y > origin and y not in seen:
                        new.append(y)
                for y in new:
                    seen.add(y)
                rec(untried + new)
                for y in new:
                    seen.discard(y)
            poly.pop()
    rec([origin])
    return counts


def soundness(d, Nmax, ntrees=None):
    D, vec = setup(d)
    stats = dict(polys=0, nodes=0, viol=0, notin=0)
    treeset = set()

    def visit(poly):
        nodes = bfs_tree(poly, d, D, vec)
        stats['polys'] += 1
        enc = []
        for p in range(len(nodes)):
            A = allowed_mask(nodes, p, D, vec)
            K = 0
            for ch in nodes[p][3]:
                K |= 1 << nodes[ch][2]
            enc.append(K)
            stats['nodes'] += 1
            if K & ~A:
                stats['viol'] += 1
        enc = tuple(enc)
        treeset.add(enc)
        if ntrees is not None and enc not in ntrees:
            stats['notin'] += 1
    counts = polycubes(d, Nmax, visit)
    stats['distinct_trees'] = len(treeset)
    return counts, stats


if __name__ == '__main__':
    d = int(sys.argv[1]); N = int(sys.argv[2]); mode = sys.argv[3] if len(sys.argv) > 3 else 'both'
    t0 = time.time()
    c, trees = enum_ngrammar(d, N, collect=(mode == 'both'))
    print(f"d={d} direct N1-grammar tree counts n=1..{N}: {c[1:]}  ({time.time()-t0:.1f}s)", flush=True)
    if mode == 'both':
        pc, st = soundness(d, N, trees)
        print(f"d={d} fixed polycube counts n=1..{N}: {pc[1:]}", flush=True)
        print(f"d={d} soundness: polycubes={st['polys']} nodes={st['nodes']} N1-rule violations={st['viol']} "
              f"BFS trees not among enumerated N1-trees={st['notin']} distinct BFS trees={st['distinct_trees']} "
              f"({time.time()-t0:.1f}s)", flush=True)
