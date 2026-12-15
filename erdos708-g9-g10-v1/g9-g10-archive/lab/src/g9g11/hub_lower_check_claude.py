#!/usr/bin/env python3
r"""Recompute the hub lower bounds of the small-values note (Lemma H, Table 'Hub constructions').

For each set A and prime set P: build b0 by CRT from the window recipe, form the window I of length
M = max A, check (H1) directly on I, compute c_p(s) from the actual elements of I \ {b0}, and print
both terms of Lemma H and their minimum.  Pure integer arithmetic; no input files.
"""
from math import prod

def vp(x, p):
    k = 0
    while x % p == 0:
        x //= p; k += 1
    return k

def crt(rs):
    x, m = 0, 1
    for r, n in rs:
        # solve x + m*k = r (mod n)
        k = ((r - x) * pow(m, -1, n)) % n
        x += m * k; m *= n
    return x % m

def c_of(vals, s):
    if s <= 0:
        return 0
    tot = 0
    for i, v in enumerate(sorted(vals, reverse=True)):
        tot += v
        if tot >= s:
            return i + 1
    return None  # not enough mass

def run(name, A, light, heavy):
    M = max(A); P = light + heavy
    N = prod(A)
    e = {p: vp(N, p) for p in P}
    b0 = crt([(p * (p - 1) // 2, p * p) for p in heavy] + [(q * q - q, q ** 3) for q in light])
    lo = b0 - (M - 1) // 2
    I = range(lo, lo + M)
    for t in I:
        if t != b0:
            assert sum(1 for p in P if t % p == 0) <= 1, (name, t)
    term0 = term1 = 0
    for p in P:
        vals = [min(vp(t, p), e[p]) for t in I if t != b0 and t % p == 0]
        a = c_of(vals, e[p]); b = c_of(vals, e[p] - vp(b0, p))
        assert a is not None and b is not None
        term0 += a; term1 += b
    term1 += 1
    print(f"{name}: M={M} x+1={lo} e={e} no-hub={term0} hub={term1} bound={min(term0, term1)}")
    return min(term0, term1)

S = lambda H, L: sorted({p * q for p in H for q in L} | {q * r for i, q in enumerate(L) for r in L[i + 1:]} | {q * q for q in L})
K = lambda H, L: sorted({p * q for p in H for q in L})
A9 = S([41, 43, 47], [29, 31]); A10 = K([79, 83], [59, 61, 67, 71, 73]); A11 = A10 + [2 * 79]
A12 = S([41, 43], [29, 31, 37])
assert len(A9) == 9 and len(A10) == 10 and len(A11) == 11 and len(A12) == 12
# A10/A11: in the note all seven primes act as light/heavy as listed in its table.
run("n=9", A9, [29, 31], [41, 43, 47])
run("n=10", A10, [59, 61, 67, 71, 73], [79, 83])
run("n=11", A11, [59, 61, 67, 71, 73], [79, 83])
run("n=12", A12, [29, 31, 37], [41, 43])
