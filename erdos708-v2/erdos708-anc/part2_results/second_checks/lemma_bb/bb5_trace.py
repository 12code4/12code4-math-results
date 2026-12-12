"""Tests for bb5_second.py (own code only).
(1) brute force: exact F(W) = max(W) * E(W) over all 5-antichains with max(W) <= NMAX (inclusion-exclusion);
    reports min F and the minimisers.
(2) soundness trace: for every such antichain (and a random sample of antichains with entries up to 3000),
    follow its root-to-leaf path in the search tree of bb5_second at bound B, and check at every node on the path
    that the node is judged feasible and that bound(node) <= F(W) (exact Fractions).
usage: python3 bb5_trace.py NMAX B NRANDOM
"""
import sys, random
from fractions import Fraction as Fr
from math import gcd
from itertools import combinations
import bb5_second as S

def lcm(a, b):
    return a // gcd(a, b) * b

def Fexact(W):
    W = sorted(W); tot = Fr(0)
    for r in range(1, len(W) + 1):
        for T in combinations(W, r):
            L = 1
            for t in T:
                L = lcm(L, t)
            tot += Fr((-1) ** (r + 1), L)
    return W[-1] * tot

def is_antichain(W):
    return all(b % a for a, b in combinations(sorted(W), 2))

ORDER = [(3, 4), (2, 4), (1, 4), (0, 4), (2, 3), (1, 3), (0, 3), (1, 2), (0, 2), (0, 1)]

def trace(W, B):
    W = sorted(W); F = Fexact(W)
    node = S.Node(list(range(5)), [Fr(1)] * 5, frozenset(), 0)
    steps = 0
    while True:
        x = S.feasible_and_least(node, B)
        if x is None:
            return ('INFEASIBLE-ON-PATH', W)
        bd = S.bound(node, x, B)
        steps += 1
        if bd > F:
            return ('BOUND>F', W, bd, F)
        pos = node.pos
        while pos < len(ORDER) and node.comp[ORDER[pos][0]] == node.comp[ORDER[pos][1]]:
            pos += 1
        if pos == len(ORDER):
            return None
        i, j = ORDER[pos]
        r = Fr(W[j], W[i])
        if r.numerator <= B:
            # same merge as in bb5_second
            comp, rho = list(node.comp), list(node.rho)
            ci, cj = comp[i], comp[j]
            scale = rho[i] / r / rho[j]
            for k in range(5):
                if comp[k] == cj:
                    comp[k] = ci; rho[k] = rho[k] * scale
            if comp[4] == ci:
                f = rho[4]
                rho = [rr / f if comp[k] == ci else rr for k, rr in enumerate(rho)]
            node = S.Node(comp, rho, node.star, pos + 1)
        else:
            node = S.Node(node.comp, node.rho, node.star | {(i, j)}, pos + 1)

def main():
    NMAX, B, NR = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    best = None; arg = []; cnt = 0; bad = 0
    for W in combinations(range(2, NMAX + 1), 5):
        if not is_antichain(W):
            continue
        cnt += 1
        F = Fexact(W)
        if best is None or F < best:
            best, arg = F, [W]
        elif F == best:
            arg.append(W)
        t = trace(W, B)
        if t is not None:
            bad += 1
            if bad <= 10: print('TRACE FAIL', t)
    print(f"brute force: {cnt} 5-antichains with max <= {NMAX}; min F = {best} = {float(best):.6f} at {arg[:5]}")
    print(f"soundness trace (B={B}) on all of them: failures = {bad}")
    rng = random.Random(708)
    bad2 = 0; done = 0
    special = [(18, 24, 27, 28, 30), (12, 15, 16, 17, 18)]
    samples = list(special)
    while len(samples) < NR:
        hi = rng.choice([50, 200, 1000, 3000])
        top = rng.randint(10, hi)
        lo = max(2, int(top / rng.uniform(1.05, 6)))
        if top - lo < 5: continue
        W = tuple(sorted(rng.sample(range(lo, top + 1), 5)))
        if is_antichain(W):
            samples.append(W)
    for W in samples:
        t = trace(W, B); done += 1
        if t is not None:
            bad2 += 1
            if bad2 <= 10: print('TRACE FAIL', t)
    print(f"random/special antichains traced: {done}, failures = {bad2}")
    for W in special:
        print(f"  F{W} = {Fexact(W)} = {float(Fexact(W)):.6f}")

main()
