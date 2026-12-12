"""Fresh referee (Dec 7): verify condition (eq:cert) of Lemma 'supersolution' from the paper text only.
x F_{P,r}(W,q) <= B q^{1+2P+r}, W = B q^{2d-2}, all P,r>=0, P+r<=d-1. Exact rationals."""
import json, sys, subprocess
from fractions import Fraction as Fr

def polymul(a, b):
    c = [Fr(0)]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                c[i+j] += x*y
    return c

def F(P, r, W, q):
    G = [Fr(1), q]
    pair = [Fr(1), Fr(2), q]
    for _ in range(P): G = polymul(G, pair)
    for _ in range(r): G = polymul(G, [Fr(1), Fr(1)])
    return sum(c * W**j / q**(j*(j-1)//2) for j, c in enumerate(G))

def check(d, x, B, q):
    W = B * q**(2*d-2)
    worst = None
    for P in range(d):
        for r in range(d - P):
            lhs = x * F(P, r, W, q); rhs = B * q**(1+2*P+r)
            ratio = lhs / rhs
            if worst is None or ratio > worst[0]: worst = (ratio, P, r)
    return worst

if __name__ == "__main__":
    data = json.loads(open(sys.argv[1]).read())
    for c in data:
        d = c["d"]
        if d not in (2,3,4,5,6,7,8,9,10,11,12): continue
        x, B, q = Fr(c["x"]), Fr(c["B"]), Fr(c["q"])
        w = check(d, x, B, q)
        ok = w[0] <= 1
        # tabulated bound vs 1/x
        tab = Fr(c["bound_1_over_x"])
        print(f"d={d} worst ratio={float(w[0]):.12f} at (P,r)={w[1:]} holds={ok} 1/x={float(1/x):.7f} 1/x<=table:{1/x<=tab}")
        # control: x raised by 1e-6 relative must fail
        wc = check(d, x*(1+Fr(1,10**6)), B, q)
        print(f"   control x*(1+1e-6): worst ratio={float(wc[0]):.12f} holds={wc[0]<=1}")
