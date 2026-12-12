"""Enumerate reachable node states (S, ex) of the window grammar with a sequential context DP.
The context after children 0..j-1 is summarised by its effect on the ex-masks of the later children."""
import sys, time
from functools import lru_cache
from window import Geo, root_state, children, bits
from rate import subsets

def explore(d, kind='A', cap=10**6, tmax=600):
    G = Geo(d, kind)
    r = root_state(G)
    seen = {r: 0}; order = [r]; stack = [r]
    t0 = time.time()
    while stack:
        st = stack.pop()
        S, ex = st
        for C in subsets(S):
            nc = C.bit_count()
            if nc == 0: continue
            # frontier of contexts: list of Csets prefixes; merge by resulting later-children states
            front = {(): None}
            for j in range(nc):
                newfront = {}
                for pre in front:
                    kids = children(G, st, C, list(pre) + [0]*(nc-len(pre)))
                    Sj, exj = kids[j]
                    if (Sj, exj) not in seen:
                        seen[(Sj, exj)] = len(order); order.append((Sj, exj)); stack.append((Sj, exj))
                    if j+1 < nc:
                        for Cj in subsets(Sj):
                            newfront[pre + (Cj,)] = None
                # merge prefixes with identical effect on all later children
                if j+1 < nc:
                    merged = {}
                    for pre in newfront:
                        full = list(pre) + [0]*(nc-len(pre))
                        kids = children(G, st, C, full)
                        key = tuple(kids[jj] for jj in range(j+1, nc))
                        merged.setdefault(key, pre)
                    front = {pre: None for pre in merged.values()}
        if len(seen) > cap or time.time()-t0 > tmax:
            print("stopped", len(seen), len(stack)); return seen
    return seen

if __name__ == '__main__':
    d = int(sys.argv[1]); t = time.time()
    s = explore(d)
    print(d, "states", len(s), f"{time.time()-t:.1f}s")
