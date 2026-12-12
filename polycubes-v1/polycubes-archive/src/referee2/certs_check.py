"""Referee 2: exact check of the per-d certificates (x, B, q) in results/certs-d2-12.json.

(1) the (P, r) condition of Lemma super:  x F_{P,r}(W,q) <= B q^{1+2P+r},  W = B q^{2d-2},  all P + r <= d-1;
(2) for small d, the type-level condition without the (P,r) reduction: for every reachable type (e,S)
    (exact slot sets from grammar_count.run, standard order),  x sum_{C subset S} prod_{c in C} B q^{|S(c)|} <= B q^{|S|};
(3) 1/x against Theorem 1:  K = (1/x - (2d-3)e) 2d/e < 3  (arb).
usage: python3 certs_check.py path/to/certs-d2-12.json [type_level_dmax]
"""
import json, sys
from fractions import Fraction as Fr
from math import comb
from collections import Counter
from flint import arb
import grammar_count as gc


def polymul(a, b):
    r = [Fr(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            r[i + j] += x * y
    return r


def F_Pr(P, r, W, q):
    G = [Fr(1), q]
    for _ in range(P):
        G = polymul(G, [Fr(1), Fr(2), q])
    for _ in range(r):
        G = polymul(G, [Fr(1), Fr(1)])
    return sum(c * W ** j / q ** comb(j, 2) for j, c in enumerate(G))


def main():
    certs = json.load(open(sys.argv[1]))
    tl = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    E1 = arb(1).exp()
    for c in certs:
        d = c['d']; x = Fr(c['x']); B = Fr(c['B']); q = Fr(c['q'])
        W = B * q ** (2 * d - 2)
        worst = Fr(0); arg = None
        for P in range(d):
            for r in range(d - P):
                ratio = x * F_Pr(P, r, W, q) / (B * q ** (1 + 2 * P + r))
                if ratio > worst:
                    worst, arg = ratio, (P, r)
        K = (arb((1 / x).numerator) / (1 / x).denominator - (2 * d - 3) * E1) * 2 * d / E1
        line = f"d={d:2d}: q>=1 {q >= 1}; max (P,r) ratio = {float(worst):.12f} at {arg} (<=1: {worst <= 1}); 1/x = {float(1/x):.6f}; K = {K.mid().str(6)}; K<3: {K < 3}"
        if d <= tl:
            # type-level check
            _, T, _ = gc.run(d, 1)               # only need the reachable types
            types = list(T)
            FULL = (1 << (2 * d)) - 1
            rank = {k: k for k in range(2 * d)}
            tw = Fr(0)
            for (e, S) in types:
                bits = [k for k in range(2 * d) if S >> k & 1]
                cnt = Counter()
                for m in range(1 << len(bits)):
                    C = [bits[i] for i in range(len(bits)) if m >> i & 1]
                    expo = 0
                    for h in C:
                        Sc = FULL & ~(1 << (h ^ 1))
                        if h != e:
                            Sc &= ~(1 << (e ^ 1))
                        for h2 in C:
                            if h2 < h and h2 // 2 != h // 2:
                                Sc &= ~(1 << h2)
                        expo += bin(Sc).count('1')
                    cnt[(len(C), expo)] += 1
                lhs = x * sum(n * B ** k * q ** ex for (k, ex), n in cnt.items())
                ratio = lhs / (B * q ** len(bits))
                tw = max(tw, ratio)
            line += f"; type-level max ratio over {len(types)} types = {float(tw):.12f} (<=1: {tw <= 1})"
        print(line)


if __name__ == '__main__':
    main()
