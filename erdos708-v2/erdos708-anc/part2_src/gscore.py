def primes_upto(n):
    s = bytearray([1]) * (n + 1); s[0:2] = b"\x00\x00"
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]: s[i*i::i] = bytearray(len(s[i*i::i]))
    return [i for i in range(n + 1) if s[i]]


def factor(d, ps):
    f = {}
    for p in ps:
        if p * p > d: break
        while d % p == 0: f[p] = f.get(p, 0) + 1; d //= p
    if d > 1: f[d] = f.get(d, 0) + 1
    return f


def omega_big(f): return sum(f.values())


def divisors(f):
    ds = [1]
    for p, k in f.items():
        ds = [x * p**j for x in ds for j in range(k + 1)]
    return ds


def is_gs(d, L, r, ps):
    f = factor(d, ps)
    if max(f) > r: return False                  # not r-smooth -> packable (paper Lemma GS)
    if omega_big(f) < 3: return False
    if L // d >= r + 1: return False
    for p in f:
        if L // (d // p) >= r + 1: return False
    for u in divisors(f):
        v = d // u
        if u > v: continue
        if omega_big(factor(u, ps)) < 2 or omega_big(factor(v, ps)) < 2: continue
        if L // v >= r + 1 and L // u >= r + 2: return False
    return True


def gs_list(L, r):
    ps = primes_upto(max(r, 2))
    out = []
    lo = L // (r + 1)
    for d in range(max(lo, 8), L + 1):
        # quick smoothness filter
        x = d
        for p in ps:
            while x % p == 0: x //= p
        if x != 1: continue
        if is_gs(d, L, r, ps): out.append(d)
    return out
