"""Fresh referee: brute-force check of Lemma (slot sets) and Corollary (count), from the paper text.
BFS from lex-least cell, FIFO, neighbours decided in fixed order of D."""
import sys, itertools
from functools import lru_cache
from collections import deque

def dirs(d):
    D = []
    for i in range(d):
        for sgn in (1, -1):
            v = [0]*d; v[i] = sgn; D.append(tuple(v))
    return D
add = lambda a, b: tuple(x+y for x, y in zip(a, b))
neg = lambda a: tuple(-x for x in a)

def polycubes(d, n):
    """fixed polycubes of size n, as frozensets normalised so lex-min cell is origin"""
    D = dirs(d); o = tuple([0]*d)
    cur = {frozenset([o])}
    for _ in range(n-1):
        nxt = set()
        for A in cur:
            for c in A:
                for h in D:
                    b = add(c, h)
                    if b not in A:
                        B = A | {b}; m = min(B)
                        nxt.add(frozenset(tuple(x-y for x, y in zip(c2, m)) for c2 in B))
        cur = nxt
    return cur

def slotset(D, e, f, earlier):  # f None for root parent
    ex = {neg(e)}
    if f is not None and f != e: ex.add(neg(f))
    ex |= {h for h in earlier if h != e and h != neg(e)}
    return [h for h in D if h not in ex]

def check_lemma(d, n):
    D = dirs(d); bad = 0; cnt = 0
    for A in polycubes(d, n):
        cnt += 1
        c0 = min(A); decided = {c0}; q = deque([c0])
        info = {c0: None}  # cell -> (parent, e, f, earlier-sibling dirs)
        kids = {}
        while q:
            u = q.popleft(); kids[u] = []
            # check slot-set claim for u (non-root): undecided neighbours lie in S(u)
            if info[u] is not None:
                p, e, f, earlier = info[u]
                S = slotset(D, e, f, earlier)
                und = [h for h in D if add(u, h) not in decided]
                if not set(und) <= set(S): bad += 1
                if len(S) != 2*d - 1 - (1 if (f is not None and f != e) else 0) - sum(1 for h in earlier if h not in (e, neg(e))): bad += 1
            for h in D:
                w = add(u, h)
                if w in decided: continue
                decided.add(w)
                if w in A:
                    fu = None if info[u] is None else info[u][1]
                    info[w] = (u, h, fu, [k for k in kids[u]])
                    kids[u].append(h); q.append(w)
        assert len(info) == n
    return cnt, bad

def grammar_counts(d, N):
    D = dirs(d)
    def childlist(e, S):
        out = []
        for k in range(len(S)+1):
            for C in itertools.combinations(S, k):
                out.append([(h, tuple(slotset(D, h, e, C[:i]))) for i, h in enumerate(C)])
        return out
    # closure of types
    root_children = childlist(None, tuple(D))
    types = {}; stack = [t for C in root_children for t in C]
    while stack:
        t = stack.pop()
        if t in types: continue
        types[t] = childlist(*t)
        stack += [u for C in types[t] for u in C]
    def mul(a, b):
        c = [0]*(N+1)
        for i, x in enumerate(a):
            if x:
                for j, y in enumerate(b):
                    if i+j > N: break
                    c[i+j] += x*y
        return c
    def apply(T, CL):
        res = [0]*(N+1)
        for C in CL:
            prod = [1] + [0]*N
            for t in C: prod = mul(prod, T[t])
            for a in range(N): res[a+1] += prod[a]
        return res
    T = {t: [0]*(N+1) for t in types}
    for _ in range(N):
        T = {t: apply(T, types[t]) for t in types}
    return apply(T, root_children)

if __name__ == "__main__":
    for d, nmax in ((2, 9), (3, 6), (4, 5)):
        gc = grammar_counts(d, nmax)
        for n in range(1, nmax+1):
            cnt, bad = check_lemma(d, n)
            print(f"d={d} n={n} polycubes={cnt} grammar_trees={gc[n]} lemma_violations={bad} count_ok={cnt<=gc[n]}")
