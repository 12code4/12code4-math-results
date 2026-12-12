"""Referee (ref1114): empirical check of Theorem TV, h(A, I) <= TV(A).
Exact h(A, I) by a DP over the window: state = residual demand vector (e_p - covered, floored at 0),
value = least number of window elements used; one pass over the elements of I (0/1 choice each).
TV(A) from the definition (sorted valuations of 1..M).  Random A (half of them drawn from
smooth numbers with Omega >= 3, the gap-smooth-like regime, half uniform), random windows
(uniform start, and starts aligned to put a multiple of lcm(A)-related numbers at the edges).
Usage: python3 tv_bound_test.py NTESTS SEED
"""
import sys, random, math
from functools import reduce


def factor(x):
    f = {}; p = 2
    while p * p <= x:
        while x % p == 0:
            f[p] = f.get(p, 0) + 1; x //= p
        p += 1
    if x > 1:
        f[x] = f.get(x, 0) + 1
    return f


def vp(t, p):
    c = 0
    while t % p == 0:
        t //= p; c += 1
    return c


def tv(A):
    M = max(A); E = {}
    for a in A:
        for p, e in factor(a).items():
            E[p] = E.get(p, 0) + e
    s = 0
    for p, e in E.items():
        vals = sorted((vp(t, p) for t in range(1, M + 1)), reverse=True)
        c = m = 0
        while c < e:
            c += vals[m]; m += 1
        s += m
    return s


def h_exact(A, x):
    M = max(A); E = {}
    for a in A:
        for p, e in factor(a).items():
            E[p] = E.get(p, 0) + e
    ps = sorted(E)
    dp = {tuple(E[p] for p in ps): 0}
    for t in range(x + 1, x + M + 1):
        v = [vp(t, p) for p in ps]
        if not any(v):
            continue
        new = dict(dp)
        for st, c in dp.items():
            s2 = tuple(max(0, a - b) for a, b in zip(st, v))
            if new.get(s2, 10 ** 9) > c + 1:
                new[s2] = c + 1
        dp = new
    return dp.get(tuple(0 for _ in ps))


def main():
    N = int(sys.argv[1]); rnd = random.Random(int(sys.argv[2]))
    smooth3 = [d for d in range(2, 61) if sum(factor(d).values()) >= 3 and max(factor(d)) <= 7]
    viol = 0; eq = 0; worst = 0; rows = []
    for it in range(N):
        n = rnd.randint(2, 6)
        if it % 2 == 0:
            pool = [d for d in smooth3 if d <= rnd.choice([24, 36, 48, 60])]
            if len(pool) < n:
                pool = smooth3
            A = sorted(rnd.sample(pool, n))
        else:
            Mx = rnd.randint(n + 1, 40)
            A = sorted(rnd.sample(range(2, Mx + 1), n))
        M = max(A)
        L = reduce(lambda a, b: a * b // math.gcd(a, b), A)
        mode = rnd.random()
        if mode < 0.5:
            x = rnd.randint(0, 10 ** 6)
        else:
            k = rnd.randint(1, 50); x = max(0, k * L - rnd.randint(0, M))
        h = h_exact(A, x); T = tv(A)
        if h is None or h > T:
            viol += 1; rows.append(("VIOLATION", A, x, h, T))
        if h == T:
            eq += 1
        worst = max(worst, h - T)
    print(f"# ref1114 TV bound test: {N} random (A, I), seed {sys.argv[2]}; violations h > TV: {viol}; "
          f"cases h = TV: {eq}; max (h - TV) = {worst}")
    for r in rows:
        print(r)


if __name__ == "__main__":
    main()
