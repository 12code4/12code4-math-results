#!/usr/bin/env python3
"""refg8_brute_m2_claude.py -- brute-force validator for refg8_hexact_m2_claude.c
(referee of notes/g8-scout-m2-claude.md).

From the definition only: for a set A with M = max A and P = prod A, h(A, I_x) for the window
I_x = {x+1, ..., x+M} is the least |B|, B subset I_x, with P | prod B (computed by a 0/1 knapsack on
true valuations of the actual integers).  h(A, I_x) is periodic in x with period prod p^{e_p}
(Entry 0 §1(f)), so max over all windows = max over 0 <= x < prod p^{e_p}.

Modes:
  python3 refg8_brute_m2_claude.py rand SEED COUNT BINARY   random small sets, compare with the C 'max' mode
  python3 refg8_brute_m2_claude.py srand SEED COUNT BINARY  random 7-smooth sets with Omega >= 2 elements
                                                             (high prime powers: exercises the K_p = J_p < e_p cap)
  python3 refg8_brute_m2_claude.py win x a1 ... an           exact h on the single window I_x (true integers)
"""
import sys, random, subprocess


def factor(m):
    f = {}
    d = 2
    while d * d <= m:
        while m % d == 0:
            f[d] = f.get(d, 0) + 1
            m //= d
        d += 1
    if m > 1:
        f[m] = f.get(m, 0) + 1
    return f


def demands(A):
    e = {}
    for a in A:
        for p, k in factor(a).items():
            e[p] = e.get(p, 0) + k
    return e


def h_window(A, x, e=None):
    if e is None:
        e = demands(A)
    M = max(A)
    ps = sorted(e)
    rad = [e[p] + 1 for p in ps]
    S = 1
    for r in rad:
        S *= r
    INF = 10 ** 9
    dp = [INF] * S
    dp[0] = 0
    for t in range(x + 1, x + M + 1):
        v = []
        for p in ps:
            k = 0
            tt = t
            while tt % p == 0:
                tt //= p
                k += 1
            v.append(k)
        if not any(v):
            continue
        for s in range(S - 1, -1, -1):
            if dp[s] >= INF:
                continue
            rem = s
            ns = 0
            stride = 1
            for j, r in enumerate(rad):
                c = rem % r
                rem //= r
                nc = min(c + v[j], r - 1)
                ns += nc * stride
                stride *= r
            if ns != s and dp[s] + 1 < dp[ns]:
                dp[ns] = dp[s] + 1
    return dp[S - 1]


def brute_max(A):
    e = demands(A)
    per = 1
    for p, k in e.items():
        per *= p ** k
    best = -1
    for x in range(per):
        hv = h_window(A, x, e)
        if hv > best:
            best = hv
    return best, per


def main():
    if sys.argv[1] == "win":
        x = int(sys.argv[2])
        A = list(map(int, sys.argv[3:]))
        print(h_window(A, x))
        return
    seed, count, binary = int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    rng = random.Random(seed)
    tested = mism = 0
    smooth = sys.argv[1] == "srand"
    while tested < count:
        if smooth:
            M = rng.randint(12, 64)
            pool = [d for d in range(4, M) if max(factor(d)) <= 7 and sum(factor(d).values()) >= 2]
            if max(factor(M)) > 7 or len(pool) < 2:
                continue
            n = rng.randint(3, min(6, len(pool) + 1))
            A = sorted(rng.sample(pool, n - 1)) + [M]
        else:
            n = rng.randint(2, 5)
            M = rng.randint(n + 1, 30)
            A = sorted(rng.sample(range(2, M), n - 1)) + [M]
        e = demands(A)
        per = 1
        for p, k in e.items():
            per *= p ** k
        if per > (60000 if smooth else 30000):
            continue
        bm, _ = brute_max(A)
        out = subprocess.run([binary, "max"], input=" ".join(map(str, A)) + "\n",
                             capture_output=True, text=True).stdout.split()
        cm = int(out[out.index("MAX") + 1])
        x = int(out[out.index("MAX") + 2].split("=")[1])
        hw = h_window(A, x, e)
        dec_ok = subprocess.run([binary, "dec", str(bm)], input=" ".join(map(str, A)) + "\n",
                                capture_output=True, text=True).stdout.split()
        dec_fail = subprocess.run([binary, "dec", str(bm - 1)], input=" ".join(map(str, A)) + "\n",
                                  capture_output=True, text=True).stdout.split()
        ok = (cm == bm and hw == bm and "OK" in dec_ok and "FAIL" in dec_fail)
        tested += 1
        if not ok:
            mism += 1
            print("MISMATCH", A, "brute", bm, "C", cm, "witness-h", hw, dec_ok, dec_fail)
    print(f"mode {sys.argv[1]} seed {seed}: tested {tested} random sets, mismatches {mism}")


if __name__ == "__main__":
    main()
