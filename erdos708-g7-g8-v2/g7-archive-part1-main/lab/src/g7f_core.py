"""Core arithmetic for the J41 finite-range g(7) computation (notes/g7-2026-11-claude.md).
Own code, written from the definitions (Lemma W', entry-draft-g7.md; Peeling Lemma / Lemma PM).

packable(ps, M, u, k): is x = prod(ps) W'-packable at (u, k) relative to M, i.e.
  x | q_1...q_s p_1...p_m, s + m <= k, p's primes, q's sorted decreasingly with q_(i) <= M/(u+i).
Reduction used (Lemma K of the note): WLOG the free primes are the m largest prime factors of x
(exchange), and the q's are an exact factorization of the rest into <= s parts (bins).
"""
from functools import lru_cache

N = 5000
SPF = list(range(N + 1))
for _i in range(2, int(N ** 0.5) + 1):
    if SPF[_i] == _i:
        for _j in range(_i * _i, N + 1, _i):
            if SPF[_j] == _j:
                SPF[_j] = _i


def isprime(n):
    return n > 1 and SPF[n] == n


def plist(n):
    out = []
    while n > 1:
        out.append(SPF[n])
        n //= SPF[n]
    return out


def fac(n):
    f = {}
    for p in plist(n):
        f[p] = f.get(p, 0) + 1
    return f


def Omega(n):
    return len(plist(n))


def in_S(n):
    """Theorem S class: primes, prime squares, squarefree semiprimes."""
    f = fac(n)
    if len(f) == 1:
        return list(f.values())[0] <= 2
    return len(f) == 2 and all(v == 1 for v in f.values())


def _binpack(ps, caps):
    """assign primes ps (descending) to bins with capacities caps; each bin product <= cap."""
    s = len(caps)
    prod = [1] * s
    fail = set()
    n = len(ps)
    # remaining-volume pruning: suffix products
    suf = [1] * (n + 1)
    for i in range(n - 1, -1, -1):
        suf[i] = suf[i + 1] * ps[i]

    def rec(i, jmin):
        if i == n:
            return True
        key = (i, jmin, tuple(prod))
        if key in fail:
            return False
        room = 1
        for j in range(s):
            room *= caps[j] // prod[j]
        if room < suf[i]:
            fail.add(key)
            return False
        p = ps[i]
        # identical consecutive primes: bins chosen in non-decreasing order (symmetry breaking)
        start = jmin if (i > 0 and ps[i - 1] == p) else 0
        seen = set()
        for j in range(start, s):
            k2 = (prod[j], caps[j])
            if k2 in seen:
                continue
            seen.add(k2)
            if prod[j] * p <= caps[j]:
                prod[j] *= p
                if rec(i + 1, j):
                    return True
                prod[j] //= p
        fail.add(key)
        return False
    return rec(0, 0)


@lru_cache(maxsize=None)
def packable(ps, M, u, k):
    """ps: tuple of primes in DESCENDING order (with multiplicity)."""
    if k < 0:
        return False
    n = len(ps)
    for m in range(0, min(k, n) + 1):
        rest = ps[m:]
        if not rest:
            return True
        s = k - m
        if s == 0:
            continue
        caps = [M // (u + i) for i in range(1, s + 1)]
        vol = 1
        for c in caps:
            vol *= c
        x = 1
        for p in rest:
            x *= p
        if x > vol or rest[0] > caps[0]:
            continue
        if _binpack(rest, caps):
            return True
    return False


def kmin(ps, M, u, kmax=12):
    for k in range(0, kmax + 1):
        if packable(ps, M, u, k):
            return k
    return kmax + 1


def ptuple(elems):
    out = []
    for a in elems:
        out += plist(a)
    return tuple(sorted(out, reverse=True))


# ---------- window-free upper bound UB (Theorem TV + Peeling Lemma + Lemma PM, recursively) ----------
# proved in the lab: g(1)=1, g(2)=2 (Entry 0), g(4)=5, g(5)=6, g(6)=8, g(7)<=10.  g(3)<=4 is
# [literature] (Erdos-Suranyi) and is NOT used.
GKNOWN = {0: 0, 1: 1, 2: 2, 4: 5, 5: 6, 6: 8, 7: 10}

_TOPV = {}


def top_vals(M, p):
    """prefix sums of the p-valuations of 1..M sorted decreasingly."""
    key = (M, p)
    if key not in _TOPV:
        vals = []
        j = 1
        while p ** j <= M:
            vals += [j] * (M // p ** j - M // p ** (j + 1))
            j += 1
        vals.sort(reverse=True)
        acc = []
        s = 0
        for v in vals:
            s += v
            acc.append(s)
        _TOPV[key] = acc
    return _TOPV[key]


def TV(X):
    """Theorem TV (Entry 22, refereed): h(X, I) <= TV(X) for every window of length max X."""
    M = max(X)
    e = {}
    for a in X:
        for p in plist(a):
            e[p] = e.get(p, 0) + 1
    tot = 0
    for p, ep in e.items():
        acc = top_vals(M, p)
        i = 0
        while acc[i] < ep:
            i += 1
        tot += i + 1
    return tot


class UBCalc:
    """UB(X) for sorted tuples X (memoised):
         UB(X) = min( TV(X), g(|X|) if proved, min_{S nonempty} UB(X\\S) + k(prod S; UB(X\\S)) ),
       caps relative to max X.  Lemma U of the note: UB(X) >= h(X, I) for every window of
       length max X (Peeling Lemma for S not containing max X, Lemma PM for S containing it)."""

    def __init__(self, gknown=GKNOWN):
        self.memo = {(): 0}
        self.g = gknown

    def ub(self, X):
        m = self.memo.get(X)
        if m is not None:
            return m
        n = len(X)
        M = X[-1]
        best = TV(X)
        if n in self.g:
            best = min(best, self.g[n])
        for mask in range(1, 1 << n):
            if best <= 1:
                break
            S = [X[i] for i in range(n) if mask >> i & 1]
            R = tuple(X[i] for i in range(n) if not mask >> i & 1)
            u = self.ub(R)
            kmax = best - 1 - u
            if kmax < 0:
                continue
            ps = ptuple(S)
            if packable(ps, M, u, kmax):
                best = u + kmin(ps, M, u, kmax)
        self.memo[X] = best
        return best
