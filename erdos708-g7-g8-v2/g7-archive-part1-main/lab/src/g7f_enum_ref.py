"""Python reference for the window-free stage.  g7f_enum.c must reproduce it exactly when run with
--no5 (this reference does not do the 5-subset test (L3c)).  Slow: use for M <= 45.
  cd src; python g7f_enum_ref.py M [M ...]
notes/g7-2026-11-claude.md section 3.  Own code."""
import sys, time
from itertools import combinations
from collections import Counter
sys.path.insert(0, '.')
from g7f_core import *


def run(M):
    if isprime(M):
        return None
    U = UBCalc()
    gs8 = set(d for d in range(2, M) if not packable(ptuple([d]), M, 8, 2))
    pool = [d for d in range(M // 9 + 1, M) if not isprime(d) and 9 * d > M]
    pool = [d for d in pool if not packable(ptuple([d, M]), M, 6, 3)]
    gpool = [d for d in pool if d in gs8]
    opool = [d for d in pool if d not in gs8]
    low = {d for d in pool if 7 * d <= M}
    pairok = {}
    def pok(a, b):
        k = (a, b) if a < b else (b, a)
        if k not in pairok:
            pairok[k] = not packable(ptuple([a, b]), M, 6, 3)
        return pairok[k]
    stats = Counter(); res = []
    for gsz in range(0, min(6, len(gpool)) + 1):
        for G in combinations(gpool, gsz):
            if sum(1 for x in G if x in low) > 1: continue
            if not all(pok(a, b) for a, b in combinations(G, 2)): continue
            ok = True
            for a, b, c in combinations(G + (M,), 3):
                if packable(ptuple([a, b, c]), M, 5, 4): ok = False; break
            if not ok: continue
            base = tuple(sorted(G + (M,)))
            f0 = 6 - gsz
            if U.ub(base) < 10 - 2 * f0:
                stats['cutG'] += 1; continue
            cand0 = [d for d in opool if all(pok(d, g) for g in G)]

            def ext(O, cand):
                stats['nodes'] += 1
                if len(O) == f0:
                    A = tuple(sorted(G + tuple(O) + (M,)))
                    if not all(in_S(a) for a in A):
                        res.append(A)
                    else:
                        stats['allS'] += 1
                    return
                for i, d in enumerate(cand):
                    if d in low and (any(c in low for c in O) or any(c in low for c in G)):
                        continue
                    T = list(G) + O + [M]
                    if any(packable(ptuple([x, y, d]), M, 5, 4) for x, y in combinations(T, 2)):
                        continue
                    f = f0 - len(O) - 1
                    bad = False
                    # every X = G + {M} + (subset of O) + {d}
                    for r in range(len(O) + 1):
                        for R in combinations(O, r):
                            X = tuple(sorted(G + R + (d, M)))
                            if U.ub(X) < 10 - 2 * (f + len(O) - r):
                                bad = True; break
                        if bad: break
                    if bad:
                        stats['cutUB'] += 1; continue
                    ext(O + [d], [e for e in cand[i + 1:] if pok(d, e)])
            ext([], cand0)
    return stats, res


for M in map(int, sys.argv[1:]):
    t = time.time()
    out = run(M)
    if out is None:
        print(M, "prime"); continue
    st, res = out
    print(M, dict(st), "residue:", len(res), f"{time.time()-t:.1f}s", res[:2], flush=True)
