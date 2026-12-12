"""Independent second method: exact h(A, I) on an explicit window by 0/1 DP
over capped demand vectors (pure Python, big integers, no shared code with C).

h_window(A, x) -> (h, B) where B is an optimal cover of {x+1..x+M}.
The DP state is the vector (min(sum v_p, e_p))_p; dp[state] = min #items.
Items are processed once each (0/1), so dp is the exact minimum.
"""
import sys
from itertools import product


def factor(n):
    f = {}
    q = 2
    while q * q <= n:
        while n % q == 0:
            f[q] = f.get(q, 0) + 1
            n //= q
        q += 1
    if n > 1:
        f[n] = f.get(n, 0) + 1
    return f


def demand(A):
    E = {}
    for a in A:
        for p, k in factor(a).items():
            E[p] = E.get(p, 0) + k
    return E


def vp(t, p):
    v = 0
    while t % p == 0:
        t //= p
        v += 1
    return v


def h_window(A, x, want_cover=True, E=None):
    if E is None:
        E = demand(A)
    M = max(A)
    ps = sorted(E)
    es = [E[p] for p in ps]
    # mixed radix encoding of capped vectors
    rad = [e + 1 for e in es]
    S = 1
    for r in rad:
        S *= r
    full = 0
    mul = 1
    muls = []
    for r, e in zip(rad, es):
        muls.append(mul)
        full += e * mul
        mul *= r
    items = []
    for i in range(1, M + 1):
        t = x + i
        vec = tuple(min(vp(t, p), e) for p, e in zip(ps, es))
        if any(vec):
            items.append((t, vec))
    INFV = 10 ** 9
    dp = [INFV] * S
    dp[0] = 0
    par = [None] * S if want_cover else None
    # decode table
    dec = []
    for s in range(S):
        v = []
        r = s
        for rr in rad:
            v.append(r % rr)
            r //= rr
        dec.append(v)
    hist = []
    for idx, (t, vec) in enumerate(items):
        new = dp[:]
        npar = par[:] if want_cover else None
        for s in range(S):
            if dp[s] >= INFV:
                continue
            v = dec[s]
            ns = 0
            for k in range(len(es)):
                ns += min(v[k] + vec[k], es[k]) * muls[k]
            if dp[s] + 1 < new[ns]:
                new[ns] = dp[s] + 1
                if want_cover:
                    npar[ns] = (s, idx, par[s])
        dp = new
        if want_cover:
            par = npar
    h = dp[full]
    B = []
    if want_cover:
        node = par[full]
        while node is not None:
            s, idx, prev = node
            B.append(items[idx][0])
            node = prev
        B.sort()
    return h, B


if __name__ == "__main__":
    A = [int(a) for a in sys.argv[2:]]
    x = int(sys.argv[1])
    h, B = h_window(A, x)
    print("h =", h, "B =", B)
