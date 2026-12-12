"""NC(n) poset: all non-crossing partitions (RGS tuples) and merge arcs (finer -> coarser, 2 blocks merged, result NC)."""
import itertools, sys, pickle, array

def is_nc_fast(p):
    n = len(p)
    last = {}
    for i, b in enumerate(p):
        last[b] = i
    stack = []
    seen = set()
    for i, b in enumerate(p):
        if b in seen:
            if not stack or stack[-1] != b:
                return False
            if last[b] == i:
                stack.pop()
        else:
            seen.add(b)
            if last[b] != i:
                stack.append(b)
    return True

def canon(p):
    m = {}
    return tuple(m.setdefault(x, len(m)) for x in p)

def all_rgs(n):
    def rec(pref, mx):
        if len(pref) == n:
            yield tuple(pref); return
        for b in range(mx + 2):
            pref.append(b)
            yield from rec(pref, max(mx, b))
            pref.pop()
    yield from rec([], -1)

def build(n):
    parts = [p for p in all_rgs(n) if is_nc_fast(p)]
    index = {p: i for i, p in enumerate(parts)}
    src = array.array("i"); dst = array.array("i")
    for i, p in enumerate(parts):
        nb = max(p) + 1
        for a in range(nb):
            for b in range(a + 1, nb):
                q = canon([a if x == b else x for x in p])
                j = index.get(q)
                if j is not None:
                    src.append(i); dst.append(j)
    return parts, index, src, dst

if __name__ == "__main__":
    # self-test vs brute-force NC definition for small n, and counts
    import math
    def is_nc_slow(p):
        for a, b, c, d in itertools.combinations(range(len(p)), 4):
            if p[a] == p[c] and p[b] == p[d] and p[a] != p[b]:
                return False
        return True
    for n in range(1, 9):
        allp = list(all_rgs(n))
        assert all(is_nc_fast(p) == is_nc_slow(p) for p in allp)
        parts, index, src, dst = build(n)
        cat = math.comb(2 * n, n) // (n + 1)
        print(n, len(parts), cat, len(src), math.comb(2 * n, n - 2) if n >= 2 else 0)
    # merge-closure generates the induced refinement order (check n <= 7 by brute force)
    for n in range(1, 8):
        parts, index, src, dst = build(n)
        N = len(parts)
        succ = [[] for _ in range(N)]
        for s, d in zip(src, dst):
            succ[s].append(d)
        def refines(x, y):  # x finer than y
            return all((x[i] == x[j]) <= (y[i] == y[j]) for i in range(n) for j in range(n))
        for i in range(N):
            reach = {i}; st = [i]
            while st:
                u = st.pop()
                for v in succ[u]:
                    if v not in reach:
                        reach.add(v); st.append(v)
            want = {j for j in range(N) if refines(parts[i], parts[j])}
            assert reach == want, (n, parts[i])
    print("merge arcs generate the refinement order on NC(n), n<=7: OK")
