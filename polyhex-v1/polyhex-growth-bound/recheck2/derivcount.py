"""Count grammar derivations directly (generative recursion, no polynomial
compilation) to cross-check the series coefficients printed by analyze.py."""
import sys, time
from functools import lru_cache
sys.path.insert(0, __import__('os').path.dirname(__file__))
from hexgram import Grammar, closure
R = int(sys.argv[1]); N = int(sys.argv[2])
G = Grammar(R); types, _ = closure(G, verbose=False)

@lru_cache(maxsize=None)
def sub(t, n):
    """dict exit -> number of derivations of size n from entry type t"""
    out = {}
    def go(Sv, dirs, budget):
        # yields (final Sv, count) using exactly `budget` more nodes
        if not dirs:
            return {Sv: 1} if budget == 0 else {}
        d, rest = dirs[0], dirs[1:]
        res = dict(go(Sv, rest, budget))
        ct = G.entry(Sv, d)
        for m in range(1, budget + 1):
            for o, c in sub(ct, m).items():
                for S2, c2 in go(Sv | G.backmap(o, d), rest, budget - m).items():
                    res[S2] = res.get(S2, 0) + c * c2
        return res
    for Sv, c in go(t | G.Nall, tuple(G.allowed(t)), n - 1).items():
        o = G.restrict(Sv); out[o] = out.get(o, 0) + c
    return out

def rootcount(n):
    tot = 0
    def go(Sv, dirs, budget):
        if not dirs: return 1 if budget == 0 else 0
        d, rest = dirs[0], dirs[1:]
        s = go(Sv, rest, budget)
        ct = G.entry(Sv, d)
        for m in range(1, budget + 1):
            for o, c in sub(ct, m).items():
                s += c * go(Sv | G.backmap(o, d), rest, budget - m)
        return s
    return go(G.O | G.Nall, tuple(G.allowed(G.O, True)), n - 1)

t0 = time.time()
print([rootcount(n) for n in range(1, N + 1)], f"({time.time()-t0:.1f}s)")
