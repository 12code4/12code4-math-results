"""Search periodic edge/vertex deletion patterns of T giving a target vertex configuration."""
import itertools, sys
import patterns as P

DIRS = [(1, 0), (0, 1), (1, -1)]          # edge (x,y)-(x+d): cell-edge AB, AC, BC (BC: cell (x, y-1))

def make_pat(PX, PY, deleted):
    """deleted: set of (x mod PX, y mod PY, k) meaning edge from (x,y) in DIRS[k]."""
    def keep(i, j):
        # AB: (i,j)-(i+1,j) is dir 0 at (i,j); AC: dir 1 at (i,j); BC: (i,j+1)-(i+1,j) is dir 2 at (i,j+1)
        return (int((i % PX, j % PY, 0) not in deleted), int((i % PX, j % PY, 1) not in deleted),
                int((i % PX, (j + 1) % PY, 2) not in deleted))
    return dict(keep=keep, PX=PX, PY=PY)

def configs(pat):
    cf = set()
    for x in range(pat["PX"] * 2):
        for y in range(pat["PY"] * 2):
            c = P.vertex_config(pat, x, y)
            if c: cf.add(P.canon_cycle(c))
    return cf

def matchings(PX, PY):
    V = [(x, y) for y in range(PY) for x in range(PX)]
    inc = {v: [] for v in V}
    E = []
    for (x, y) in V:
        for k, d in enumerate(DIRS):
            w = ((x + d[0]) % PX, (y + d[1]) % PY)
            e = (x, y, k); E.append((e, (x, y), w))
            inc[(x, y)].append((e, w)); inc[w].append((e, (x, y)))
    used = {}
    def rec(i, chosen):
        while i < len(V) and V[i] in used: i += 1
        if i == len(V): yield set(chosen); return
        v = V[i]
        for e, w in inc[v]:
            if w == v or w in used: continue
            used[v] = used[w] = 1; chosen.append(e)
            yield from rec(i + 1, chosen)
            chosen.pop(); del used[v]; del used[w]
    yield from rec(0, [])

if __name__ == "__main__":
    target = tuple(int(t) for t in sys.argv[1].split(","))
    found = 0
    for PX, PY in [(2, 2), (2, 4), (4, 2), (4, 4), (3, 3), (6, 2), (2, 6)]:
        for M in matchings(PX, PY):
            pat = make_pat(PX, PY, M)
            if configs(pat) == {P.canon_cycle(target)}:
                print(PX, PY, sorted(M)); found += 1
                if found > 5: sys.exit()
