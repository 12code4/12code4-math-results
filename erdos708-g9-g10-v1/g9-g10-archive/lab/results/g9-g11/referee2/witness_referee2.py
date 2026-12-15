"""Referee 2: rebuild the lower-bound witnesses g(10) >= 14 (K_{2,5}) and g(11) >= 15 (K_{2,5} + 2*79)
from notes/large-n-lower-opus.md Sec. 1 (window recipe) and Sec. 5, with own code.
Lower bound: Lemma H (proved in that note; re-derived by the referee) evaluated on the actual window,
with (H1) checked by brute force over the window; primes outside the hub set P are dropped from the
demand (dropping demand can only lower h).  Then an exact ILP value and an explicit cover, checked by
big-integer divisibility."""
import math
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from collections import Counter
light, heavy = [59, 61, 67, 71, 73], [79, 83]
def vp(t, p):
    v = 0
    while t % p == 0: t //= p; v += 1
    return v
def crt(rs):
    x, m = 0, 1
    for r, q in rs:
        # solve x + m*k = r mod q
        k = ((r - x) * pow(m, -1, q)) % q
        x, m = x + m * k, m * q
    return x, m
b0, mod = crt([(p * (p - 1) // 2, p * p) for p in heavy] + [(q * q - q, q ** 3) for q in light])
for extra in ([], [2 * 79]):
    A = sorted([q * p for q in light for p in heavy] + extra)
    n, M = len(A), max(A)
    assert len(set(A)) == n
    lo, hi = b0 - (M - 1) // 2, b0 + (M - 1) // 2 + ((M - 1) % 2)
    I = list(range(lo, hi + 1)); assert len(I) == M and b0 in I and lo >= 1
    e = Counter()
    for a in A:
        x = a; p = 2
        while x > 1:
            while x % p == 0: e[p] += 1; x //= p
            p += 1
    P = light + heavy
    # (H1): every t != b0 in I divisible by at most one prime of P
    h1 = all(sum(1 for p in P if t % p == 0) <= 1 for t in I if t != b0)
    def c(p, r):
        if r <= 0: return 0
        vals = sorted((min(vp(t, p), e[p]) for t in I if t != b0 and t % p == 0), reverse=True)
        s = 0
        for k, v in enumerate(vals, 1):
            s += v
            if s >= r: return k
        return 10 ** 9
    nohub = sum(c(p, e[p]) for p in P)
    hub = 1 + sum(c(p, e[p] - vp(b0, p)) for p in P)
    LB = min(nohub, hub)
    # exact ILP on this window, full demand (all primes of prod A)
    ps = sorted(e)
    cols = [t for t in I if any(t % p == 0 for p in ps)]
    V = np.array([[min(vp(t, p), e[p]) for t in cols] for p in ps], dtype=float)
    res = milp(c=np.ones(len(cols)), constraints=LinearConstraint(V, lb=[e[p] for p in ps], ub=np.inf),
               integrality=np.ones(len(cols)), bounds=Bounds(0, 1))
    C = [t for t, y in zip(cols, res.x) if y > 0.5]
    cover_ok = math.prod(C) % math.prod(A) == 0
    print("n=%d M=%d A=%s" % (n, M, A))
    print("  window start x = b0 - %d - 1, b0 = %d (mod %d); (H1) holds: %s" % ((M - 1) // 2, b0, mod, h1))
    print("  Lemma H: no-hub %d, hub %d => h >= %d [proved, given Lemma H]" % (nohub, hub, LB))
    print("  ILP optimum %d (status %d); cover of size %d checked by big-integer divisibility: %s" % (len(C), res.status, len(C), cover_ok))
