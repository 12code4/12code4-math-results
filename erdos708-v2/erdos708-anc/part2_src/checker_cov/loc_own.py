# Checker's own Prop LOC (S27 note §3: Lemma CB capacities, Lemma D3, Prop LOC), exact integers.
# Written from the note's statement only.  Any partition of the integer interval into bins is allowed (the number of
# values in (a, b] is at most the sum of the bin capacities), so we try geometric partitions and, if needed, a DP.
import sys
from math import ceil


def cap(x, X, M, kk):
    """capacity of the integer bin (x, X] at level kk (Lemma CB): (least K >= 2 with CS(K) >= kk or BF(K) >= kk) - 1,
    or X - x if none.  CS(K) = K^2 t^2 / (K t + K(K-1) + 2 t q h), BF(K) = K t - K(K-1)/2 - t q h,
    t = ceil(M/X) - 1 (needs t >= 1), q = floor(K^2/4), h = (X - x - 1)/(x + 1)."""
    w = X - x
    if w <= 0:
        return 0
    if X >= M:
        return w
    t = -(-M // X) - 1
    if t < 1:
        return w
    for K in range(2, w + 1):
        q = K * K // 4
        # CS(K) >= kk  <=>  K^2 t^2 (x+1) >= kk (K t (x+1) + K(K-1)(x+1) + 2 t q (X-x-1))
        if K * K * t * t * (x + 1) >= kk * (K * t * (x + 1) + K * (K - 1) * (x + 1) + 2 * t * q * (X - x - 1)):
            return K - 1
        # BF(K) >= kk  <=>  (2Kt - K(K-1))(x+1) - 2 t q (X-x-1) >= 2 kk (x+1)
        if (2 * K * t - K * (K - 1)) * (x + 1) - 2 * t * q * (X - x - 1) >= 2 * kk * (x + 1):
            return K - 1
    return w


def geo_partition_sum(a, b, M, kk, r):
    s, X = 0, b
    while X > a:
        x = int(X / r)
        if x >= X:
            x = X - 1
        if x < a:
            x = a
        s += cap(x, X, M, kk)
        X = x
    return s


def dp_sum(a, b, M, kk, r):
    pts = [a]
    y = float(max(a, 1))
    while True:
        y *= r
        z = int(ceil(y))
        if z >= b:
            break
        if z > pts[-1]:
            pts.append(z)
    pts.append(b)
    best = [0] + [None] * (len(pts) - 1)
    for i in range(1, len(pts)):
        best[i] = min(best[j] + cap(pts[j], pts[i], M, kk) for j in range(i))
    return best[-1]


def Nhat(a, b, M, kk, need=None):
    if b <= a:
        return 0
    best = b - a
    for r in (1.2, 1.1, 1.05, 1.03, 1.02, 1.01, 1.005):
        best = min(best, geo_partition_sum(a, b, M, kk, r))
        if need is not None and best <= need:
            return best
    for r in (1.01, 1.003):
        best = min(best, dp_sum(a, b, M, kk, r))
    return best


def loc(n, M):
    """Prop LOC at (n, M): returns (pass, min slack, worst k)"""
    minslack, wk = None, None
    for k in range(n + 2, 2 * n + 1):
        if (k - 1) * (k + 2) <= 2 * M:
            continue
        kk = k - 1
        a = 2 * M // (k + 2)
        b1 = k - 1
        b2 = (k + 3) // 2 - 1            # ceil((k+2)/2) - 1
        room = k - n - 1                 # need 1 + N1 + N2(N2+1)/2 <= room
        N2 = Nhat(a, b2, M, kk)
        N1 = Nhat(a, b1, M, kk, need=room - 1 - N2 * (N2 + 1) // 2)
        slack = room - (1 + N1 + N2 * (N2 + 1) // 2)
        if minslack is None or slack < minslack:
            minslack, wk = slack, k
    return (minslack is None or minslack >= 0), minslack, wk


if __name__ == '__main__':
    for line in sys.stdin:
        n, M = map(int, line.split())
        print(n, M, *loc(n, M), flush=True)
