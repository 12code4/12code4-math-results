#!/usr/bin/env python3
"""Referee 276 (fresh): independent check of the rho_4 table vvs_q4_d200_s75.txt (Lemma VVs, S38 §2).

Own code, written from the definitions in notes/d4low-claude-2026-12-04.md §2 and
notes/vvstar-claude-2026-12-04.md §3.  Exact Fractions / integers only.

  rho4_ref.py shapes TABLE         recompute rho_4(s) from the definition at every grid s of TABLE,
                                   with TABLE's S column; report rows where own > table (invalid) or own < table
  rho4_ref.py brute TABLE N        every primitive 4-antichain with max <= N and t <= 15/2:
                                   R(V) <= rho_4(least grid s >= t(V))
  rho4_ref.py vv10                 Sh_4(S = 10) without any t / ratio pruning: list the R values > 0.84
"""
import sys
import time
from fractions import Fraction as F
from math import gcd
from itertools import combinations

Q = 4
C4 = F(6, 7)


def lcm(a, b):
    return a // gcd(a, b) * b


def load(path):
    rows = []
    for line in open(path):
        if line.startswith("#") or not line.strip():
            continue
        f = line.split()
        rows.append((F(f[0]), F(f[1]), int(f[2]), int(f[3])))
    return rows


def Rval(W):
    num = sum(F(1, lcm(v, w)) for v in W for w in W if v != w)
    den = sum(F(1, v) for v in W)
    return num / den


def tval(W):
    m = max(W)
    return sum(F(m, v) for v in W)


def is_antichain(W):
    return all(w % v for v, w in combinations(sorted(W), 2))


def normalize(W):
    g = 0
    for x in W:
        g = gcd(g, x)
    return tuple(sorted(x // g for x in W))


def sigma(r):
    a = 2
    while F(a + 1, a) > r:
        a += 1
    return 2 * a + 1


def tight_pairs(W, S):
    out = []
    for v, w in combinations(W, 2):
        g = gcd(v, w)
        if (v + w) // g < S:
            out.append((v, w))
    return out


def connected(W, S):
    W = list(W)
    adj = {x: set() for x in W}
    for v, w in tight_pairs(W, S):
        adj[v].add(w); adj[w].add(v)
    seen = {W[0]}
    st = [W[0]]
    while st:
        x = st.pop()
        for y in adj[x]:
            if y not in seen:
                seen.add(y); st.append(y)
    return len(seen) == len(W)


def max_tight_ratio(W, S):
    rs = [F(max(v, w), min(v, w)) for v, w in tight_pairs(W, S)]
    return max(rs) if rs else F(1)


def gen_shapes(S, rmax, smax, q=Q, prune=True):
    """Leaf extension (Lemma 3 of S33) with the VVs pruning at (rmax, smax).
    Returns {m: set of normalised shapes}.  prune=False: no ratio / t pruning (plain Sh_m(S))."""
    pairs = []
    for a in range(2, S):
        for b in range(2, S):
            if a != b and a + b < S and gcd(a, b) == 1:
                if not prune or F(max(a, b), min(a, b)) <= rmax:
                    pairs.append((a, b))
    sh = {1: {(1,)}}
    for m in range(2, q + 1):
        new = set()
        for W in sh[m - 1]:
            for w in W:
                for a, b in pairs:
                    X = set(a * x for x in W)
                    y = b * w
                    if y in X:
                        continue
                    X.add(y)
                    Z = normalize(X)
                    if Z in new:
                        continue
                    if not is_antichain(Z):
                        continue
                    if not connected(Z, S):
                        continue  # cannot happen (pair (a w, b w) is tight); kept as a guard
                    if prune:
                        if tval(Z) > smax - (q - m):
                            continue
                        if max_tight_ratio(Z, S) > rmax:
                            continue
                    new.add(Z)
        sh[m] = new
    return sh


def rho_def(s, S, shapes_info, q=Q):
    """rho_q(s) from the definition, given shapes_info[m] = list of (t, maxtightratio, R) for a superset
    of Sh_m(S; s) generated at a larger s."""
    r = s - (q - 1)
    L = max(S, sigma(r))
    best = F(2 * (q - 1), L)            # m = 1, R(singleton) = 0
    for m in range(2, q + 1):
        vals = [R for (t, mr, R) in shapes_info[m] if t <= s - (q - m) and mr <= r]
        if vals:
            best = max(best, max(vals) + F(2 * (q - m), L))
    return min(C4, best), L


def cmd_shapes(path):
    rows = load(path)
    blocks = {}
    for s, rho, S, L in rows:
        blocks.setdefault(S, []).append((s, rho, L))
    bad = less = 0
    for S, lst in sorted(blocks.items(), reverse=True):
        smax = max(s for s, _, _ in lst)
        t0 = time.time()
        sh = gen_shapes(S, smax - (Q - 1), smax)
        info = {m: [(tval(W), max_tight_ratio(W, S), Rval(W)) for W in sh[m]] for m in sh}
        print(f"S={S}: s in [{min(s for s,_,_ in lst)}, {smax}], generated at s={smax}: "
              + ", ".join(f"|Sh_{m}|={len(sh[m])}" for m in range(2, Q + 1)) + f" ({time.time()-t0:.1f}s)", flush=True)
        for s, rho, L in lst:
            own, Lown = rho_def(s, S, info)
            if own > rho:
                bad += 1
                print(f"  INVALID s={s}: own {own} > table {rho}")
            elif own < rho:
                less += 1
                print(f"  own smaller s={s}: own {own} < table {rho}")
            if Lown != L:
                print(f"  L differs at s={s}: own {Lown}, table {L}")
    print(f"rows {len(rows)}: own > table (invalid): {bad}; own < table: {less}; equal: {len(rows) - bad - less}")


def cmd_brute(path, N):
    rows = load(path)
    tab = {s: rho for s, rho, _, _ in rows}
    smax = max(tab)
    t0 = time.time()
    cnt = fails = 0
    worst = F(0)
    wit = None
    tight = {}
    for d in range(2, N + 1):
        for c in range(2, d):
            if d % c == 0:
                continue
            for b in range(2, c):
                if c % b == 0 or d % b == 0:
                    continue
                # t = d/a + d/b + d/c + 1 <= 15/2  ->  d/a <= 13/2 - d/b - d/c
                rest = F(13, 2) - F(d, b) - F(d, c)
                if rest < 1:
                    continue
                amin = max(1, -((-d * rest.denominator) // rest.numerator))   # a >= d / rest
                for a in range(amin, b):
                    if b % a == 0 or c % a == 0 or d % a == 0:
                        continue
                    if gcd(gcd(a, b), gcd(c, d)) != 1:
                        continue
                    t = F(d, a) + F(d, b) + F(d, c) + 1
                    if t > F(15, 2):
                        continue
                    cnt += 1
                    x = (t - 4) * 200
                    j = -((-x.numerator) // x.denominator)
                    s = 4 + F(j, 200)
                    rho = tab[s] if s <= smax else C4
                    V = (a, b, c, d)
                    Lc = lcm(lcm(a, b), lcm(c, d))
                    num = sum(Lc // lcm(v, w) for v in V for w in V if v != w)
                    den = sum(Lc // v for v in V)
                    if num * rho.denominator > rho.numerator * den:
                        fails += 1
                        if fails <= 10:
                            print("FAIL", V, F(num, den), "t", t, "rho", rho)
                    q = F(num, den) / rho
                    if q > worst:
                        worst, wit = q, (V, F(num, den), t, s, rho)
                    if q == 1:
                        tight[s] = V
    print(f"brute N={N}: primitive 4-antichains with t <= 15/2: {cnt}; failures {fails}; "
          f"max R/rho = {worst} at {wit}; grid rows attained with equality: {len(tight)} ({time.time()-t0:.0f}s)")


def cmd_vv10():
    sh = gen_shapes(10, None, None, prune=False)
    vals = sorted(((Rval(W), W, tval(W)) for W in sh[4]), reverse=True)
    print(f"Sh_4(S=10), no pruning: {len(sh[4])} shapes; |Sh_3| = {len(sh[3])}, |Sh_2| = {len(sh[2])}")
    for R, W, t in vals[:8]:
        print(f"  R = {R} = {float(R):.5f}  W = {W}  t = {t} = {float(t):.4f}")
    m3 = max(Rval(W) for W in sh[3])
    print(f"max R on Sh_3(S=10) = {m3}; tails: m=1: {F(6,10)}, m=2: {F(2,5)+F(4,10)}, m=3 (c3 + 2/10): {F(20,31)+F(2,10)}")


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "shapes":
        cmd_shapes(sys.argv[2])
    elif cmd == "brute":
        cmd_brute(sys.argv[2], int(sys.argv[3]))
    elif cmd == "vv10":
        cmd_vv10()
