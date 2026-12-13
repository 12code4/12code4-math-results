#!/usr/bin/env python3
"""Own randomized test (exact rational arithmetic) of the window comparison
(Lemma 5, inequality (4), of Paliy's note of 2026-12-12):

  for every price vector z in [0,1]^{primes <= M} and every window I of M consecutive
  positive integers,
      Gamma := sum_{x in I} (W(x)-1)_+  -  sum_{a<=M} (W(a)-2)_+
            >=  (1/2) sum_{x in I} g0(V(x))  +  sum_{a<=M} H(a),
  W(x) = sum_p z_p v_p(x),  V(x) = sum_p min(1, z_p v_p(x)),
  g0(t) = min(1, (t-1)_+),  H = g0(W) - g0(V).

The intermediate inequality  sum_I f(V) - sum_{a<=M} (V(a)-2)_+ >= (1/2) sum_I g0(V)
is tested as well (the reported slack is the smaller of the two).
A passed random test is evidence, not a proof.  Usage: gap_test.py SEED TRIALS MMAX
"""
import sys, random
from fractions import Fraction as Fr

def primes_upto(n):
    s = bytearray([1]) * (n + 1); s[:2] = b'\0\0'
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]: s[i * i::i] = bytearray(len(s[i * i::i]))
    return [i for i in range(n + 1) if s[i]]

def vals(x, ps):
    out = []
    for p in ps:
        v = 0
        while x % p == 0:
            x //= p; v += 1
        out.append(v)
    return out

def stats(x, ps, z):
    v = vals(x, ps)
    W = sum(zp * vp for zp, vp in zip(z, v))
    V = sum(min(Fr(1), zp * vp) for zp, vp in zip(z, v))
    return W, V

def pos(t): return t if t > 0 else Fr(0)
def g0(t): return min(Fr(1), pos(t - 1))

def random_prices(rng, ps, M):
    mode = rng.randrange(7)
    den = rng.choice([1, 2, 3, 4, 5, 6, 8, 12, 20])
    z = []
    for p in ps:
        if mode == 0:   zp = Fr(rng.randint(0, den), den)
        elif mode == 1: zp = Fr(rng.randint(0, den), den) if rng.random() < 0.3 else Fr(0)
        elif mode == 2: zp = Fr(1)
        elif mode == 3:  # prices near 2 log p / log M (the natural scale), rounded
            import math
            zp = min(Fr(1), Fr(round(2 * math.log(p) / math.log(M) * den * rng.uniform(0.5, 1.5)), den))
        elif mode == 4: zp = Fr(1, max(1, rng.randint(1, 6))) if p <= rng.choice([3, 7, 13, 31]) else Fr(0)
        elif mode == 5: zp = Fr(rng.randint(0, den), den) if p * p <= M else Fr(rng.randint(den // 2, den), den)
        else:           zp = Fr(1) if rng.random() < 0.5 else Fr(rng.randint(0, den), den)
        z.append(zp)
    return z

def random_start(rng, ps, M):
    mode = rng.randrange(5)
    if mode == 0: return rng.randint(1, 3 * M)
    if mode == 1: return rng.randint(1, 10 ** rng.randint(3, 30))
    # adversarial: put a highly divisible number at a random offset inside the window
    L = 1
    for p in ps:
        if rng.random() < 0.7:
            L *= p ** rng.randint(1, 4)
    off = rng.randint(0, M - 1)
    x0 = L * rng.randint(1, 5) - off
    return max(1, x0)

def one(rng, M):
    ps = primes_upto(M)
    z = random_prices(rng, ps, M)
    live = [(p, zp) for p, zp in zip(ps, z) if zp > 0]
    lp = [p for p, _ in live]; lz = [zp for _, zp in live]
    x0 = random_start(rng, lp or ps[:1], M)
    J = Fr(0); G0 = Fr(0)
    for x in range(x0, x0 + M):
        W, V = stats(x, lp, lz)
        J += pos(W - 1); G0 += g0(V)
    S2 = Fr(0); HH = Fr(0)
    for a in range(1, M + 1):
        W, V = stats(a, lp, lz)
        S2 += pos(W - 2); HH += g0(W) - g0(V)
    lhs = J - S2; rhs = G0 / 2 + HH
    # second, stronger intermediate inequality used in the proof (the "V-part"):
    #   sum_I f(V) - sum_{a<=M} (V(a)-2)_+ >= (1/2) sum_I g0(V)
    FV = Fr(0)
    for x in range(x0, x0 + M):
        _, V = stats(x, lp, lz); FV += pos(V - 1)
    SV2 = Fr(0)
    for a in range(1, M + 1):
        _, V = stats(a, lp, lz); SV2 += pos(V - 2)
    slack_v = FV - SV2 - G0 / 2
    return min(lhs - rhs, slack_v), (M, x0, z)

if __name__ == '__main__':
    seed, trials, mmax = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    rng = random.Random(seed)
    worst = None; bad = 0
    for t in range(trials):
        M = rng.randint(2, mmax)
        slack, data = one(rng, M)
        if slack < 0:
            bad += 1
            print('VIOLATION', slack, data[0], data[1], [str(q) for q in data[2]])
        if worst is None or slack < worst[0]:
            worst = (slack, data[0], data[1])
    print(f'seed {seed}: {trials} trials, M in [2,{mmax}], violations {bad}, smallest slack {worst[0]} (M={worst[1]}, x0={worst[2]})')
