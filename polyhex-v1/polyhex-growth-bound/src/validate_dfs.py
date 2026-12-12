"""Brute-force validation of dfs_state grammar: every (polyhex, root) DFS tree must be a
derivation of the grammar system, and grammar series coefficients must dominate n*A(n)."""
import sys, warnings
warnings.filterwarnings("ignore")
sys.setrecursionlimit(10000)
import dfs_state as G

def polyhexes(nmax):
    """fixed polyhexes as frozensets, normalised by translation, sizes 1..nmax (Redelmeier-free BFS growth)."""
    def norm(P):
        mq = min(p[0] for p in P); 
        cells = sorted(P)
        # translate so that min cell (lexicographic) is at origin
        m = min(P)
        return frozenset(G.sub(p, m) for p in P)
    levels = [set(), {frozenset([(0, 0)])}]
    for n in range(2, nmax + 1):
        nxt = set()
        for P in levels[-1]:
            for p in P:
                for d in G.D:
                    c = G.add(p, d)
                    if c not in P:
                        nxt.add(norm(P | {c}))
        levels.append(nxt)
    return levels

def check(P, root, tlist, types, outs):
    """simulate real DFS and grammar in parallel; return True if derivation exists."""
    tested = {root}
    ok = [True]
    def visit(v, inc, gtype):
        # gtype: grammar type of v (in v's canonical frame)
        if gtype not in types:
            ok[0] = False; return 0
        ti = types[gtype]
        kind, S = gtype
        # real: untested neighbours in order
        order = list(range(6)) if inc is None else [(inc + o) % 6 for o in G.ORDER]
        U = [G.add(v, G.D[k]) for k in order if G.add(v, G.D[k]) not in tested]
        # grammar allowed slots (in canonical frame -> absolute)
        rotback = 0 if inc is None else inc
        allowed = [G.add(v, G.rotk(s, rotback)) for s in G.children_slots(gtype)]
        kids = [c for c in U if c in P]
        for c in kids:
            if c not in allowed:
                ok[0] = False
        # grammar must list them in same order
        if [c for c in allowed if c in kids] != kids:
            ok[0] = False
        tested.update(U)
        # grammar state Sv in canonical frame
        Sv = S | G.tomask(G.children_slots(gtype))
        for c in kids:
            k_abs = G.DI[G.sub(c, v)]
            crel = G.rotk(G.sub(c, v), -rotback)   # c in v's canonical frame
            ct = G.child_type(Sv, crel)
            o = visit(c, k_abs, ct)
            if not ok[0]:
                return 0
            ci = types[ct]
            if o not in outs[ci]:
                ok[0] = False; return 0
            Sv |= G.back(o, crel)
        return Sv & G.parent_visible_mask(gtype)
    root_t = ('root', G.tomask([(0, 0)]))
    visit(root, None, root_t)
    return ok[0]

if __name__ == "__main__":
    R = int(sys.argv[1]); nmax = int(sys.argv[2])
    tlist, types, outs = G.build(R, verbose=False)
    levels = polyhexes(nmax)
    for n in range(1, nmax + 1):
        bad = 0; tot = 0
        for P in levels[n]:
            for r in P:
                Q = frozenset(G.sub(p, r) for p in P)
                tot += 1
                if not check(Q, (0, 0), tlist, types, outs):
                    bad += 1
        print(f"R={R} n={n} A(n)={len(levels[n])} pairs={tot} failures={bad}", flush=True)
