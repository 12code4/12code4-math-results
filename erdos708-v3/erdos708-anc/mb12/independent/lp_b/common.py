"""Common definitions, written from the statements of Part III
mathematical statements only (Lemmas D-F), not from the programs in mb12/.

Notation (Part III):
  R = sqrt(M), k_p = floor(log_p M), E_min(p) = floor(R/p)+1  (=1 for p > R)
  W(x) = sum_p z_p v_p(x),  V(x) = sum_p min(1, z_p v_p(x))
  g0(t) = min(1, max(t-1, 0)),  H(x) = g0(W(x)) - g0(V(x))
  h_q = sum_{i=2}^{k_q} H(q^i) + sum_{p in P, p != q, j >= 2, p^j q <= M} H(p^j q)
  delta_q = max_{1 <= d <= M/q} g0(V(d))
  c_q = max(1 - z_q - h_q - delta_q, 0)
  T(b) = sum_{p | b} v_p(b)/E_p * c_p,   B(b) = max(2 - W(b), 0)
"""
from fractions import Fraction as Fr
from math import isqrt


def spf_table(n):
    spf = list(range(n + 1))
    i = 2
    while i * i <= n:
        if spf[i] == i:
            for j in range(i * i, n + 1, i):
                if spf[j] == j:
                    spf[j] = i
        i += 1
    return spf


_SPF_N = 0
_SPF = [0, 1]


def ensure_spf(n):
    global _SPF_N, _SPF
    if n > _SPF_N:
        _SPF = spf_table(max(n, 2 * _SPF_N, 1000))
        _SPF_N = len(_SPF) - 1
    return _SPF


def factor(x):
    """dict prime -> exponent (x >= 1)."""
    spf = ensure_spf(x)
    f = {}
    while x > 1:
        p = spf[x]
        e = 0
        while x % p == 0:
            x //= p
            e += 1
        f[p] = e
    return f


def primes_upto(n):
    spf = ensure_spf(n)
    return [p for p in range(2, n + 1) if spf[p] == p]


def k_of(p, M):
    """floor(log_p M) by integer arithmetic (0 if p > M)."""
    k = 0
    t = p
    while t <= M:
        k += 1
        t *= p
    return k


def E_min(p, M):
    """floor(sqrt(M)/p) + 1.  floor(sqrt(M)/p) = floor(isqrt(M)/p) for integers p >= 1.
    Cross-checked in tests against the real-number definition via p*p*e*e <= M."""
    return isqrt(M) // p + 1


def E_min_slow(p, M):
    """largest e >= 0 with (p*e)^2 <= M, plus 1  (i.e. floor(sqrt(M)/p)+1), no isqrt."""
    e = 0
    while (p * (e + 1)) ** 2 <= M:
        e += 1
    return e + 1


def g0(t):
    one = Fr(1)
    zero = Fr(0)
    u = t - 1
    if u < zero:
        u = zero
    if u > one:
        u = one
    return u


def direct_eval(M, P, z, E=None, want_all=False):
    """Exact evaluation straight from the definitions.
    M: int; P: iterable of primes <= M; z: dict prime->Fraction in [0,1] (missing = 0;
    entries off P are ignored, i.e. treated as 0); E: dict prime->int (default E_min).
    Returns dict with c (dict), worst (b, T, B) maximizing T-B, list of violations,
    and max ratio T/B over b with B>0, T>0.
    """
    P = sorted(set(P))
    Pset = set(P)
    assert all(p <= M for p in P)
    zz = {p: Fr(z.get(p, 0)) for p in P}
    assert all(0 <= v <= 1 for v in zz.values())
    if E is None:
        E = {p: E_min(p, M) for p in P}
    one = Fr(1)
    zero = Fr(0)
    W = [zero] * (M + 1)
    V = [zero] * (M + 1)
    facs = [None] * (M + 1)
    for x in range(1, M + 1):
        f = factor(x)
        facs[x] = f
        w = zero
        v = zero
        for p, e in f.items():
            if p in Pset:
                t = zz[p] * e
                w += t
                v += t if t < one else one
        W[x] = w
        V[x] = v
    G = [zero] * (M + 1)   # g0(V(x))
    H = [zero] * (M + 1)
    for x in range(1, M + 1):
        G[x] = g0(V[x])
        H[x] = g0(W[x]) - G[x]
        assert H[x] >= 0
    PM = [zero] * (M + 1)  # prefix max of g0(V(d)), d = 1..x
    cur = zero
    for x in range(1, M + 1):
        if G[x] > cur:
            cur = G[x]
        PM[x] = cur
    c = {}
    hh = {}
    dd = {}
    for q in P:
        kq = k_of(q, M)
        h = zero
        for i in range(2, kq + 1):
            h += H[q ** i]
        for p in P:
            if p == q:
                continue
            if p * p * q > M:
                # P sorted ascending: larger p also fail
                break
            j = 2
            while p ** j * q <= M:
                h += H[p ** j * q]
                j += 1
        delta = PM[M // q]
        val = one - zz[q] - h - delta
        c[q] = val if val > zero else zero
        hh[q] = h
        dd[q] = delta
    worst = None
    viol = []
    maxratio = None
    allrows = []
    for b in range(1, M + 1):
        f = facs[b]
        if not all(p in Pset for p in f):
            continue
        T = zero
        for p, e in f.items():
            T += Fr(e, E[p]) * c[p]
        Bv = 2 - W[b]
        if Bv < zero:
            Bv = zero
        diff = T - Bv
        if worst is None or diff > worst[3]:
            worst = (b, T, Bv, diff)
        if diff > 0:
            viol.append((b, T, Bv))
        if Bv > 0 and T > 0:
            r = T / Bv
            if maxratio is None or r > maxratio[0]:
                maxratio = (r, b, T, Bv)
        if want_all:
            allrows.append((b, T, Bv))
    return {"c": c, "h": hh, "delta": dd, "worst": worst, "viol": viol,
            "maxratio": maxratio, "rows": allrows, "W": W}


def mu(b, M):
    f = factor(b)
    return sum(Fr(e, E_min(p, M)) for p, e in f.items())


def smooth_upto(primes, N):
    """All positive integers <= N whose prime factors lie in `primes`,
    as list of (value, exponent-tuple)."""
    out = [(1, tuple([0] * len(primes)))]
    for idx, p in enumerate(primes):
        new = []
        for val, ex in out:
            v = val
            e = 0
            while v <= N:
                exl = list(ex)
                exl[idx] = e
                new.append((v, tuple(exl)))
                v *= p
                e += 1
        out = new
    return [t for t in out if t[0] <= N]
