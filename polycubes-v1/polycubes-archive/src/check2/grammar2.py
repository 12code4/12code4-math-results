"""Checker's own test of the validity lemma and of the supersolution identity,
written from the lemma statement only.

Directions: index i in 0..2d-1, axis i//2, sign + for even i; opposite = i ^ 1.
Fixed child order: increasing index (e1, -e1, e2, -e2, ...).
Node type = (e, S): e = direction parent -> node (None for the root),
S = frozenset of slot directions.  Rule (from the lemma):
  root: S = all + directions (the root is the lexicographically least cell);
  child c = v + h of v, v of type (e, S), chosen set C subset of S:
     S(c) = all directions  minus  {-h}                      (parent)
                            minus  {-e} if e is not None and h != e   (turn)
                            minus  {h' in C : h' < h, h' != -h}       (earlier
                                                    perpendicular siblings)
Tests:
  1. validity: for every animal (own enumeration), BFS as in the lemma; at each
     processed cell the undecided neighbours form a subset of S.  [brute force]
  2. counts: a_d(n) <= number of grammar trees with n nodes.         [exact]
  3. certificate, geometric form: for every reachable type,
     x * sum_C prod_c B q^|S(c)| <= B q^|S|, and the sum equals the closed
     form F(P, r) of c2core.                                          [exact]
Usage: python3 grammar2.py animals | counts | cert ../../results/certs-d2-12.json
"""
import sys, json, time
from itertools import combinations
from collections import deque
from gmpy2 import mpq


def child_types(d, e, S, C):
    """C: sorted tuple of chosen directions; returns list of (h, S(c))"""
    D = frozenset(range(2 * d))
    out = []
    for i, h in enumerate(C):
        rem = {h ^ 1}
        if e is not None and h != e:
            rem.add(e ^ 1)
        for h2 in C[:i]:
            if h2 != (h ^ 1):
                rem.add(h2)
        out.append((h, D - rem))
    return out


def subsets(S):
    S = sorted(S)
    for k in range(len(S) + 1):
        for C in combinations(S, k):
            yield C


def reachable_types(d):
    root = (None, frozenset(range(0, 2 * d, 2)))
    seen = {root}
    todo = [root]
    while todo:
        e, S = todo.pop()
        for C in subsets(S):
            for t in child_types(d, e, S, C):
                if t not in seen:
                    seen.add(t)
                    todo.append(t)
    return root, seen


# ---------- 1. validity on real animals ----------
def step(cell, i):
    c = list(cell)
    c[i // 2] += 1 if i % 2 == 0 else -1
    return tuple(c)


def animals(d, nmax):
    """fixed animals up to translation, as frozensets normalised so that the
    lexicographically least cell is the origin"""
    def norm(cells):
        m = min(cells)
        return frozenset(tuple(a - b for a, b in zip(c, m)) for c in cells)
    level = {frozenset([tuple([0] * d)])}
    yield 1, level
    for n in range(2, nmax + 1):
        nxt = set()
        for A in level:
            for c in A:
                for i in range(2 * d):
                    u = step(c, i)
                    if u not in A:
                        nxt.add(norm(A | {u}))
        level = nxt
        yield n, level


def check_animal(d, A):
    """BFS of the lemma; returns number of processed cells, raises on violation"""
    root = min(A)
    decided = {root}
    # lexicographically smaller neighbours of the root are not in A
    queue = deque([(root, None, frozenset(range(0, 2 * d, 2)))])
    for i in range(1, 2 * d, 2):
        assert step(root, i) not in A
        decided.add(step(root, i))
    count = 0
    while queue:
        v, e, S = queue.popleft()
        count += 1
        free = [i for i in range(2 * d) if step(v, i) not in decided]
        if not set(free) <= S:
            raise AssertionError(("free set not inside slot set", sorted(A), v, e, sorted(S), free))
        C = tuple(i for i in free if step(v, i) in A)
        for i in free:
            decided.add(step(v, i))
        for h, Sc in child_types(d, e, S, C):
            queue.append((step(v, h), h, Sc))
    assert count == len(A), "BFS tree does not span the animal"
    return count


def run_animals(limits):
    for d, nmax in limits:
        t0 = time.time()
        tot = 0
        cells = 0
        counts = []
        for n, level in animals(d, nmax):
            counts.append(len(level))
            for A in level:
                cells += check_animal(d, A)
            tot += len(level)
        print(f"d={d} n<={nmax}: {tot} animals, {cells} cells, zero violations; a_d(n) = {counts}  ({time.time()-t0:.0f} s)")


# ---------- 2. exact numbers of grammar trees ----------
def tree_counts(d, N):
    root, types = reachable_types(d)
    types = list(types)
    idx = {t: i for i, t in enumerate(types)}
    # structure: for each type the list of child-type index tuples, one per subset C
    prods = []
    for (e, S) in types:
        prods.append([tuple(idx[t] for t in child_types(d, e, S, C)) for C in subsets(S)])
    T = [[0] * (N + 1) for _ in types]          # T[t][n] = trees with n nodes
    for _ in range(N):                          # height iteration, exact up to degree N
        new = []
        for ti in range(len(types)):
            acc = [0] * (N + 1)
            for kids in prods[ti]:
                p = [0] * (N + 1)
                p[1] = 1                        # the node itself: x
                for k in kids:
                    tk = T[k]
                    r = [0] * (N + 1)
                    for a in range(1, N + 1):
                        if p[a]:
                            for b in range(1, N + 1 - a):
                                if tk[b]:
                                    r[a + b] += p[a] * tk[b]
                    p = r
                for a in range(N + 1):
                    acc[a] += p[a]
            new.append(acc)
        T = new
    return len(types), T[idx[root]]


KNOWN = {  # fixed polycube counts (OEIS A001168, A001931, A151830), cross-checked by run_animals for small n
    2: [1, 2, 6, 19, 63, 216, 760, 2725, 9910, 36446, 135268, 505861],
    3: [1, 3, 15, 86, 534, 3481, 23502, 162913, 1152870, 8294738],
    4: [1, 4, 28, 234, 2162, 21272, 218740, 2323730],
}


def run_counts():
    for d, N in ((2, 12), (3, 9), (4, 7)):
        t0 = time.time()
        ntypes, t = tree_counts(d, N)
        ok = all(KNOWN[d][n - 1] <= t[n] for n in range(1, N + 1))
        print(f"d={d}: {ntypes} reachable types; grammar trees t(n), n=1..{N}: {t[1:]}")
        print(f"      a_d(n) <= t(n) for all n <= {N}: {ok};  t(N)/t(N-1) = {t[N]/t[N-1]:.4f}  ({time.time()-t0:.0f} s)")


# ---------- 3. certificate on the reachable types, geometric form ----------
def run_cert(path, dmax):
    from c2core import F_struct
    for cert in json.load(open(path)):
        d = cert["d"]
        if d > dmax:
            continue
        t0 = time.time()
        q, B, x = mpq(cert["q"]), mpq(cert["B"]), mpq(cert["x"])
        W = B * q ** (2 * d - 2)
        qp = [q**k for k in range(2 * d + 1)]
        root, types = reachable_types(d)
        worst = (mpq(0), None)
        structs = set()
        for (e, S) in types:
            if e is None:
                continue
            assert e in S and (e ^ 1) not in S
            tot = mpq(0)
            for C in subsets(S):
                term = mpq(1)
                for h, Sc in child_types(d, e, S, C):
                    term *= B * qp[len(Sc)]
                tot += term
            # closed form
            perp = S - {e}
            P = sum(1 for h in perp if h % 2 == 0 and (h ^ 1) in perp)
            r = len(perp) - 2 * P
            assert tot == F_struct(W, q, P, r), "closed form F(P,r) disagrees with the geometric sum"
            structs.add((len(S), P, r))
            ratio = x * tot / (B * qp[len(S)])
            if ratio > worst[0]:
                worst = (ratio, (len(S), P, r))
            assert ratio <= 1, ("certificate fails", d, e, sorted(S))
        print(f"d={d}: {len(types)-1} reachable non-root types, {len(structs)} slot structures; geometric sum = F(P,r) on all; "
              f"x*sum <= B q^|S| on all; worst ratio {float(worst[0]):.12f} at (k,P,r)={worst[1]}  ({time.time()-t0:.0f} s)")


if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "animals":
        run_animals(((2, 10), (3, 7), (4, 6)))
    elif mode == "counts":
        run_counts()
    elif mode == "cert":
        run_cert(sys.argv[2], int(sys.argv[3]) if len(sys.argv) > 3 else 5)
