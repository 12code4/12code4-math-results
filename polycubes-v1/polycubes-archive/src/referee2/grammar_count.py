"""Referee 2: grammar-tree counts and a direct test of the supersolution (Steps 2-3).

Types are (e, S) with S a bitmask over the 2d directions (index k: axis k//2, sign + iff k even),
for a fixed order of the directions. The child of a node of direction e (e = None for the root)
in direction h, given the child set C, has slot set
    D minus {-h} minus {-e if e is not None and h != e} minus {h' in C earlier than h, h' perp h}.
T_tau = x * sum_{C subset S} prod_{c in C} T_{tau(c)}, solved as power series to degree N.

Outputs
  g_d(n), the number of grammar trees with n nodes (must be >= a_d(n));
  for the theorem's parameters s = 1/(2d), W = s + 9/2 s^2, q = 1 + s + 7/2 s^2 - 10 s^3,
  x = W q / F_d(W,q), B = W q^{-(2d-2)}: the exact partial sums T_tau^{<=N}(x), which must be
  <= B q^{|S|} for every type that occurs (Lemmas super + mono), and T_root^{<=N}(x).
usage: python3 grammar_count.py d N [order]
"""
import sys
from fractions import Fraction as Fr
from math import comb
from functools import lru_cache


def neg(k): return k ^ 1
def perp(a, b): return a // 2 != b // 2


def run(d, N, order_name='std'):
    D = list(range(2 * d))
    if order_name == 'std':
        order = D
    elif order_name == 'split':
        order = [2 * i for i in range(d)] + [2 * i + 1 for i in range(d)]
    else:
        order = D[::-1]
    rank = {k: i for i, k in enumerate(order)}
    FULL = (1 << (2 * d)) - 1

    def child_slots(e, h, C):
        S = FULL & ~(1 << neg(h))
        if e is not None and h != e:
            S &= ~(1 << neg(e))
        for h2 in C:
            if rank[h2] < rank[h] and perp(h2, h):
                S &= ~(1 << h2)
        return S

    def subsets(S):
        bits = [k for k in D if S >> k & 1]
        for m in range(1 << len(bits)):
            yield [bits[i] for i in range(len(bits)) if m >> i & 1]

    # collect reachable types
    types = {}
    stack = []
    root_children = {}
    for C in subsets(FULL):
        root_children[tuple(C)] = [(h, child_slots(None, h, C)) for h in C]
        for t in root_children[tuple(C)]:
            if t not in types:
                types[t] = None; stack.append(t)
    trans = {}
    while stack:
        e, S = stack.pop()
        lst = []
        for C in subsets(S):
            ch = [(h, child_slots(e, h, C)) for h in C]
            lst.append(ch)
            for t in ch:
                if t not in types:
                    types[t] = None; stack.append(t)
        trans[(e, S)] = lst

    def mul(a, b):
        r = [0] * (N + 1)
        for i, ai in enumerate(a):
            if ai:
                for j in range(N + 1 - i):
                    r[i + j] += ai * b[j]
        return r

    T = {t: [0] * (N + 1) for t in types}
    for it in range(N):                     # after it+1 rounds, coefficients up to degree it+1 are exact
        newT = {}
        for t in types:
            acc = [0] * (N + 1)
            for ch in trans[t]:
                p = [1] + [0] * N
                for c in ch:
                    p = mul(p, T[c])
                for i in range(N + 1):
                    acc[i] += p[i]
            newT[t] = [0] + acc[:N]
        T = newT
    acc = [0] * (N + 1)
    for C, ch in root_children.items():
        p = [1] + [0] * N
        for c in ch:
            p = mul(p, T[c])
        for i in range(N + 1):
            acc[i] += p[i]
    root = [0] + acc[:N]
    return types, T, root


def params(d):
    s = Fr(1, 2 * d)
    W = s + Fr(9, 2) * s * s
    q = 1 + s + Fr(7, 2) * s * s - 10 * s ** 3
    # F_d = sum_j [z^j] (1+qz)(1+2z+qz^2)^{d-1} W^j q^{-C(j,2)}
    G = [Fr(1), q]
    P = [Fr(1), Fr(2), q]
    for _ in range(d - 1):
        G = [sum(G[i] * P[j - i] for i in range(max(0, j - 2), min(j, len(G) - 1) + 1)) for j in range(len(G) + 2)]
    F = sum(c * W ** j / q ** comb(j, 2) for j, c in enumerate(G))
    x = W * q / F
    B = W / q ** (2 * d - 2)
    return s, W, q, F, x, B


def main():
    d, N = int(sys.argv[1]), int(sys.argv[2])
    order = sys.argv[3] if len(sys.argv) > 3 else 'std'
    types, T, root = run(d, N, order)
    print(f"d={d} N={N} order={order} reachable non-root types: {len(types)}")
    print("g_d(n) =", root[1:])
    s, W, q, F, x, B = params(d)
    print(f"1/x = F_d/(Wq) = {float(1/x):.6f}")
    worst = 0.0
    for (e, S), ser in T.items():
        val = sum(c * x ** n for n, c in enumerate(ser))
        bound = B * q ** bin(S).count('1')
        r = val / bound
        if r > 1:
            print("VIOLATION", e, bin(S), float(r))
        worst = max(worst, float(r))
    print(f"max over types of T^(<=N)(x) / (B q^|S|) = {worst:.6f}  (must be <= 1)")
    rv = sum(c * x ** n for n, c in enumerate(root))
    print(f"T_root^(<=N)(x) = {float(rv):.6f}; ratios g(n+1)/g(n):",
          [round(root[n + 1] / root[n], 4) for n in range(1, N) if root[n]])


if __name__ == '__main__':
    main()
