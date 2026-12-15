# For u in (8,9,10): which M <= 25599 have some d <= M with kappa_M(d; u) >= 3 ?
# kappa(d;u) <= 2  iff  d = 1, prime, or semiprime, or d composite with (u+1)d <= M,
#   or d = x*p (x composite, p prime) with (u+1)x <= M,
#   or d = x*y (x >= y composite) with (u+1)x <= M and (u+2)y <= M.
import sys
N = 25599
spf = list(range(N + 1))
for i in range(2, int(N ** .5) + 1):
    if spf[i] == i:
        for j in range(i * i, N + 1, i):
            if spf[j] == j: spf[j] = i
def Om(x):
    c = 0
    while x > 1: x //= spf[x]; c += 1
    return c
def divs(x):
    ds = [1]
    while x > 1:
        p = spf[x]; k = 0
        while x % p == 0: x //= p; k += 1
        ds = [d * p ** j for d in ds for j in range(k + 1)]
    return ds
for u in (8, 9, 10):
    bad = [0] * (N + 2)   # difference array of bad M intervals [d, req)
    worst = []
    for d in range(4, N + 1):
        if Om(d) <= 2: continue
        req = (u + 1) * d
        for x in divs(d):
            y = d // x
            if y < 2 or x < 2: continue
            if Om(x) >= 2 and Om(y) == 1: req = min(req, (u + 1) * x)
            if Om(x) >= 2 and Om(y) >= 2 and x >= y: req = min(req, max((u + 1) * x, (u + 2) * y))
        if req > d:
            lo, hi = d, min(req, N + 1)
            if lo < hi: bad[lo] += 1; bad[hi] -= 1; worst.append((d, req))
    run = 0; badM = []
    for M in range(N + 1):
        run += bad[M]
        if run > 0: badM.append(M)
    last = max(badM) if badM else None
    print("u=%d: number of bad M <= %d: %d, largest bad M: %s" % (u, N, len(badM), last))
    print("   d with req > d and req > 400:", [w for w in worst if w[1] > 400][:40])
