"""Brute-force check of the one-node inequality behind Theorem A, for small d:
for every incoming direction e, turn flag, and every set S' of available directions (S' subset of
D minus {-e}, minus {-f} when turned), the exact expectation
   G(S') = sum_{C subset S'} p^|C| (1-p)^{|S'|-|C|} sum_{c in C} q^{|S(c)|}
with |S(c)| computed from the explicit slot-set rule, is <= Phi * q^{|S'|}.
Exact rationals except Phi (ball arithmetic).  Usage: python3 brute_node.py d C beta
"""
import sys, itertools
from fractions import Fraction as F
from flint import fmpq, arb
from thmA import phi_real

def run(d, C, beta):
    D = [(i, sg) for i in range(d) for sg in (1, -1)]
    neg = lambda z: (z[0], -z[1])
    s = F(1, 2 * d); p = 1 / (2 * d - F(5, 2) + F(int(C.p), int(C.q)) / d); q = 1 + s + F(int(beta.p), int(beta.q)) * s * s
    Phi = phi_real(d, C, beta)
    worst = 0.0; count = 0
    for e in D:
        for f in [e] + [z for z in D if z[0] != e[0]]:   # f = e: straight; else turned, -f blocked
            avail = [z for z in D if z != neg(e) and (f == e or z != neg(f))]
            for r in range(len(avail) + 1):
                for Sp in itertools.combinations(avail, r):   # in global order
                    G = F(0)
                    for k in range(len(Sp) + 1):
                        for Cc in itertools.combinations(Sp, k):
                            pr = p ** k * (1 - p) ** (len(Sp) - k)
                            for j, z in enumerate(Cc):
                                Sc = set(D) - {neg(z)}
                                if z != e: Sc.discard(neg(e))
                                for h in Cc[:j]:
                                    if h[0] != z[0]: Sc.discard(h)
                                G += pr * q ** len(Sc)
                    rhs = q ** len(Sp)
                    ratio = G / rhs
                    count += 1
                    assert arb(ratio.numerator) / ratio.denominator < Phi, (e, f, Sp)
                    worst = max(worst, float(ratio))
    print(f"d={d} C={C} beta={beta}: {count} configurations, max G/q^|S'| = {worst:.9f} < Phi = {Phi.mid().str(10)}")

if __name__ == "__main__":
    f = lambda x: fmpq(*map(int, x.split('/'))) if '/' in x else fmpq(int(x))
    run(int(sys.argv[1]), f(sys.argv[2]), f(sys.argv[3]))
