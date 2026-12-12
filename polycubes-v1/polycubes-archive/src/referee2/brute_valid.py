"""Referee 2: independent brute-force test of the slot-set lemma (Step 1 / Lemma valid).

Written from the statement in notes/theorem-all-d.md and paper/polycubes.tex only
(no code of the lead, checker or earlier referees was read before writing it).

For every fixed polycube with n cells in Z^d (Redelmeier enumeration, root = lex-least
cell), run the BFS of the lemma under a given order of the 2d directions and assert, at
the moment each non-root cell v = p + e (p = g + f) is taken from the queue:
  (a) each claimed cell is already decided: p; v - f if p is not the root and f != e;
      v + h for each child p + h of p queued before v with h perpendicular to e;
  (b) these cells are pairwise distinct and none is v + e (so e is in S(v));
  (c) every child of v has its direction in S(v), and |S(v)| = 2d-1-[f!=e]-m(v);
  (d) the direction tree decodes back to the same animal.
Mutations (deliberately wrong extra exclusions) are run to show the test can fail.

usage: python3 brute_valid.py d nmax [order ...] [--mutant M]
  order: std (+e1,-e1,+e2,...), split (+e1..+ed,-e1..-ed), rev, rand<seed>
"""
import sys, random
from collections import deque


def make_dirs(d, n):
    Bs = 2 * n + 3
    vecs = []
    for i in range(d):
        step = Bs ** (d - 1 - i)          # first coordinate most significant => int order = lex order
        vecs.append((i, +1, step))
        vecs.append((i, -1, -step))
    return Bs, vecs                        # index k: axis k//2, sign + for even k


def order_perm(d, name):
    D = list(range(2 * d))
    if name == 'std':
        return D
    if name == 'split':
        return [2 * i for i in range(d)] + [2 * i + 1 for i in range(d)]
    if name == 'rev':
        return D[::-1]
    if name.startswith('rand'):
        r = random.Random(int(name[4:]))
        r.shuffle(D)
        return D
    raise ValueError(name)


def animals(d, nmax):
    """Redelmeier: yield (n, cells) for every fixed polycube with n <= nmax cells, root = lex-least = origin."""
    Bs, vecs = make_dirs(d, nmax)
    off = nmax + 1
    origin = sum(off * Bs ** (d - 1 - i) for i in range(d))
    steps = [v[2] for v in vecs]
    seen = {origin}
    cells = []

    def rec(untried):
        while untried:
            c = untried.pop()
            cells.append(c)
            yield len(cells), cells
            if len(cells) < nmax:
                new = []
                for s in steps:
                    u = c + s
                    if u > origin and u not in seen:
                        seen.add(u); new.append(u)
                yield from rec(untried + new)
                for u in new:
                    seen.discard(u)
            cells.pop()
    yield from rec([origin])
    return


def perp(a, b):
    return a // 2 != b // 2


def neg(k):
    return k ^ 1


def check(cells, d, steps, order, mutant=None):
    A = set(cells)
    root = min(A)
    decided = {root}
    parent = {root: None}
    dirn = {root: None}
    children = {}
    q = deque([root])
    tree = []                              # per processed cell, tuple of child directions
    while q:
        v = q.popleft()
        p = parent[v]
        claimed = []
        if p is not None:
            e = dirn[v]
            claimed.append((p, neg(e)))
            f = dirn[p]
            if f is not None and f != e:
                claimed.append((v - steps[f], neg(f)))
            sibs_before = []
            for (c, h) in children[p]:
                if c == v:
                    break
                sibs_before.append(h)
            for h in sibs_before:
                if perp(h, e):
                    claimed.append((v + steps[h], h))
            # mutations: wrong extra exclusions
            if mutant == 'later_sibs':
                after = False
                for (c, h) in children[p]:
                    if c == v:
                        after = True; continue
                    if after and perp(h, e):
                        claimed.append((v + steps[h], h))
            elif mutant == 'plus_f' and f is not None and f != e:
                claimed.append((v + steps[f], f))
            elif mutant == 'ggp' and f is not None and parent[p] is not None:
                ff = dirn[parent[p]]
                if ff is not None and ff != f and ff != e and ff != neg(e) and ff != neg(f):
                    claimed.append((v - steps[ff], neg(ff)))
            # (a) all claimed cells decided
            for (c, h) in claimed:
                if mutant is None and c not in decided:   # mutants: let (c) be the detector
                    return ('undecided-claimed', v, h)
            # (b) distinct, and e not excluded
            cs = [c for c, _ in claimed]
            if mutant is None and len(set(cs)) != len(cs):
                return ('not-distinct', v)
            excl = {h for _, h in claimed}
            if e in excl:
                return ('e-excluded', v)
            m = sum(1 for h in sibs_before if perp(h, e))
            size = 2 * d - len(excl)
            if mutant is None and size != 2 * d - 1 - (1 if (f is not None and f != e) else 0) - m:
                return ('size', v)
        else:
            excl = set()
        kids = []
        for k in order:
            u = v + steps[k]
            if u in decided:
                continue
            decided.add(u)
            if u in A:
                if k in excl:              # (c)
                    return ('child-outside-S', v, k)
                parent[u] = v; dirn[u] = k
                kids.append((u, k))
                q.append(u)
        children[v] = kids
        tree.append(tuple(k for _, k in kids))
    # (d) decode
    pos = [root]; out = {root}; i = 0
    for kd in tree:
        c = pos[i]; i += 1
        for k in kd:
            u = c + steps[k]
            if u in out:
                return ('decode-collision',)
            out.add(u); pos.append(u)
    if out != A:
        return ('decode',)
    return None


def main():
    args = sys.argv[1:]
    mutant = None
    if '--mutant' in args:
        i = args.index('--mutant'); mutant = args[i + 1]; del args[i:i + 2]
    d, nmax = int(args[0]), int(args[1])
    orders = args[2:] or ['std']
    Bs, vecs = make_dirs(d, nmax)
    steps = [v[2] for v in vecs]
    perms = [order_perm(d, o) for o in orders]
    counts = [0] * (nmax + 1)
    bad = [0] * len(orders)
    first = [None] * len(orders)
    for n, cells in animals(d, nmax):
        counts[n] += 1
        for j, perm in enumerate(perms):
            r = check(cells, d, steps, perm, mutant)
            if r is not None:
                bad[j] += 1
                if first[j] is None:
                    first[j] = (n, r)
    print(f"d={d} nmax={nmax} mutant={mutant} counts={counts[1:]}")
    for o, b, fst in zip(orders, bad, first):
        print(f"  order {o}: failures {b}" + (f" first {fst}" if fst else ""))


if __name__ == '__main__':
    main()
