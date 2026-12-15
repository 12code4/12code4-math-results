"""Referee: recompute the lower-bound witnesses g(9)>=12, g(10)>=14, g(11)>=15 of
notes/large-n-lower-opus.md section 5 (sets given explicitly; windows by the section-1 recipe).
Exact h on the window by an ILP (scipy/HiGHS) over the window elements divisible by a prime
of A, with capped valuations; plus the Lemma-H lower-bound certificate computed from the
actual window, and the optimal cover checked by big-integer multiplication."""
import numpy as np, time
from math import prod
from scipy.optimize import milp, LinearConstraint, Bounds


def vp(x, p):
    c = 0
    while x % p == 0:
        x //= p; c += 1
    return c


def crt(congs):
    x, m = 0, 1
    for a, n in congs:
        # solve x + m*k = a mod n
        k = ((a - x) * pow(m, -1, n)) % n
        x, m = x + m * k, m * n
    return x % m, m


def window(light, heavy, M):
    congs = [(p * (p - 1) // 2, p * p) for p in heavy] + [(q * q - q, q ** 3) for q in light]
    b0, mod = crt(congs)
    lo = (M - 1) // 2
    while b0 - lo < 1:
        b0 += mod
    return b0, b0 - lo, b0 + (M - 1 - lo)        # I = [start, end], length M


def solve(name, A, light, heavy, claim):
    t0 = time.time()
    A = sorted(A); n = len(A); M = A[-1]
    assert len(set(A)) == n and min(A) >= 2
    Hp = sorted(set(light) | set(heavy))                   # hub primes (Lemma H)
    P = sorted({p for a in A for p in range(2, a + 1) if a % p == 0 and all(p % d for d in range(2, int(p ** .5) + 1))})
    e = {p: sum(vp(a, p) for a in A) for p in P}
    assert prod(A) == prod(p ** e[p] for p in P)          # P = all primes of A
    b0, s, t = window(light, heavy, M)
    assert t - s + 1 == M and s >= 1
    els = sorted({x for p in P for x in range(s + (-s) % p, t + 1, p)})
    V = np.array([[min(vp(x, p), e[p]) for p in P] for x in els], dtype=float)
    # ILP: min sum x  s.t.  V^T x >= e
    res = milp(c=np.ones(len(els)), constraints=LinearConstraint(V.T, lb=[e[p] for p in P], ub=np.inf),
               integrality=np.ones(len(els)), bounds=Bounds(0, 1))
    assert res.status == 0, res.message
    B = [els[i] for i in range(len(els)) if res.x[i] > 0.5]
    h = len(B)
    assert prod(B) % prod(A) == 0                         # big-integer check of the cover
    # LP relaxation bound for information
    lp = milp(c=np.ones(len(els)), constraints=LinearConstraint(V.T, lb=[e[p] for p in P], ub=np.inf),
              bounds=Bounds(0, 1))
    # Lemma H certificate on the actual window
    W = list(range(s, t + 1))
    H1 = all(sum(1 for p in Hp if x % p == 0) <= 1 for x in W if x != b0)

    def c_p(p, r):
        if r <= 0:
            return 0
        vals = sorted((min(vp(x, p), e[p]) for x in els if x != b0 and x % p == 0), reverse=True)
        k = 0
        for v in vals:
            if r <= 0:
                break
            r -= v; k += 1
        return k if r <= 0 else 10 ** 6

    nohub = sum(c_p(p, e[p]) for p in Hp)                 # demand restricted to hub primes: a lower bound
    hub = 1 + sum(c_p(p, e[p] - vp(b0, p)) for p in Hp)
    cert = min(nohub, hub) if H1 else None
    print(f"{name}: n={n} M={M} window start={s} (b0={b0}, {len(str(s))} digits) relevant elements={len(els)}")
    print(f"   exact h (ILP, HiGHS optimal) = {h}; LP bound {lp.fun:.3f}; (H1) holds: {H1}; Lemma-H certificate "
          f"min(no-hub {nohub}, hub {hub}) = {cert}; claim g >= {claim}: {'HOLDS' if h >= claim and (cert or 0) >= claim else 'CHECK'}  ({time.time() - t0:.1f}s)")
    return h, cert, s


if __name__ == "__main__":
    # n = 9, S(3,2): light 29, 31 | heavy 41, 43, 47
    A9 = [29 * 29, 31 * 31, 29 * 31] + [q * p for q in (29, 31) for p in (41, 43, 47)]
    solve("g(9)>=12  S(3,2)", A9, [29, 31], [41, 43, 47], 12)
    # n = 10, K_{2,5}: light 59..73 | heavy 79, 83
    L10 = [59, 61, 67, 71, 73]
    A10 = [q * p for q in L10 for p in (79, 83)]
    solve("g(10)>=14 K2,5", A10, L10, [79, 83], 14)
    # n = 11, K_{2,5} + 2*79
    solve("g(11)>=15 K2,5+2*79", A10 + [2 * 79], L10, [79, 83], 15)
