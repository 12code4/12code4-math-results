# cntlow: new counting row of Theorem 10 (m >= 3 small values), first checker.  Exact integers / Fractions.
# Note: notes/counting-lower-claude-2026-12-04.md.  Conditions, for M >= c n^2 (all checked at M = ceil(c n1^2), n1 the
# least n of a block; every condition is monotone in M in the favourable direction, see the note section 5):
#   S1, Ch, P2   (Hall for small values alone; as in S23, unchanged)
#   TRI          (k <= n+1):  kappa(rho1, rho2) * M >= (n + 7)(2n - 1), kappa = inf of v3*E over admissible triple
#                shapes (Lemma K3), rho1 = (2n-1)(n+1)/M, rho2 = (2n-1)(n+3)/(2M);  or the old l01 (Triple'').
#   LOC          (k >= n+2):  for every k in [n+2, 2n]:  1 + N1 + N2(N2+1)/2 <= k - n - 1, where
#                N1 = capacity of the integers in (floor(2M/(k+2)), k-1] and N2 = capacity of
#                (floor(2M/(k+2)), ceil((k+2)/2) - 1] (Lemma L2 + Lemma D3 + Lemma CB of the note), each a sum of per-bin
#                capacities over a partition found by dynamic programming on a geometric grid of endpoints.
# usage: cnt.py c lo hi [grid]   -> per-condition last failure in [lo, hi] and the counting threshold
import sys, math, time
from fractions import Fraction as F

# ---------------------------------------------------------------- Lemma CB: capacity of one bin
def cap_bin(M, x, X, kk):
    """Bin = integers in (x, X], 0 <= x < X < M.  Returns the largest K such that K values in the bin might still have
    a union of <= kk multiples in some window; i.e. (least K >= 2 with CS(K) >= kk or BF(K) >= kk) - 1, capped by X - x.
    CS(K) = K^2 t^2 / (K t + K(K-1) + 2 t q h),  BF(K) = K t - K(K-1)/2 - t q h,
    t = ceil(M/X) - 1, q = floor(K^2/4), h = (X - x - 1)/(x + 1).  Union > CS(K) and > BF(K) for K >= 2."""
    W = X - x
    if W <= 1: return W
    t = -(-M // X) - 1
    if t < 1: return W
    num_h, den_h = X - x - 1, x + 1
    for K in range(2, W + 1):
        q = K * K // 4
        # CS(K) >= kk  <=>  K^2 t^2 den_h >= kk ((K t + K(K-1)) den_h + 2 t q num_h)
        if K * K * t * t * den_h >= kk * ((K * t + K * (K - 1)) * den_h + 2 * t * q * num_h): return K - 1
        # BF(K) >= kk  <=>  (2 K t - K(K-1)) den_h - 2 t q num_h >= 2 kk den_h
        if (2 * K * t - K * (K - 1)) * den_h - 2 * t * q * num_h >= 2 * kk * den_h: return K - 1
        if K >= 300: return W                    # give up: the whole bin (always a valid bound)
    return W

def grid_pts(a, b, g):
    pts = [b]; y = b
    while True:
        y2 = int(y / g)
        if y2 >= y: y2 = y - 1
        if y2 <= a: break
        pts.append(y2); y = y2
    pts.append(a)
    return pts[::-1]

def capsum(M, a, b, kk, g=1.01):
    """Upper bound for the number of values in the integers of (a, b] when the union is <= kk: min over partitions
    (endpoints on a geometric grid) of the sum of bin capacities.  Returns (bound, partition)."""
    if b <= a: return 0, []
    pts = grid_pts(a, b, g); L = len(pts)
    best = [0] + [None] * (L - 1); arg = [None] * L
    for j in range(1, L):
        full = 0
        for i in range(j - 1, -1, -1):
            cbin = cap_bin(M, pts[i], pts[j], kk)
            val = best[i] + cbin
            if best[j] is None or val < best[j]: best[j] = val; arg[j] = i
            full = full + 1 if cbin == pts[j] - pts[i] else 0
            if full >= 3: break
    part = []; j = L - 1
    while j > 0:
        i = arg[j]; part.append((pts[i], pts[j], cap_bin(M, pts[i], pts[j], kk))); j = i
    return best[-1], part[::-1]

# ---------------------------------------------------------------- LOC
def dbound(M, k2, g=1.01):
    """Bound on D for every violator with |P| = k <= k2 (all k of a block [k1, k2]): 1 + N1 + N2(N2+1)/2."""
    a = (2 * M) // (k2 + 2)
    N1, p1 = capsum(M, a, k2 - 1, k2 - 1, g)
    b2 = -(-(k2 + 2) // 2) - 1
    N2, p2 = capsum(M, a, b2, k2 - 1, g) if b2 > a else (0, [])
    return 1 + N1 + N2 * (N2 + 1) // 2, (a, N1, N2, p1, p2)

def loc_block(c, n1, n2, g=1.01, cert=None):
    """LOC for every n in [n1, n2] and every M >= c n1^2.  Returns (ok, min slack, k at min, info)."""
    M = -((-c.numerator * n1 * n1) // c.denominator)
    k = n1 + 2; worst = None; kb = 1
    while k <= 2 * n2:
        # region where 2M >= (k-1)(k+2): interval empty, D <= 1, need 1 <= k - n - 1 (true for k >= n+2)
        if 2 * M >= (k - 1) * (k + 2): k += 1; continue
        k2 = min(2 * n2, k + kb - 1)
        D, info = dbound(M, k2, g)
        need = max(k - n2 - 1, 1)               # min over k' in [k, k2] and n in [n1, min(n2, k'-2)] of k' - n - 1
        sl = need - D
        if sl < 0 and kb > 1: kb = max(1, kb // 4); continue
        if worst is None or sl < worst[0]: worst = (sl, k, k2, info[:3])
        if cert is not None: cert.append((n1, n2, M, k, k2, D, info))
        if sl < 0: return False, worst
        k = k2 + 1; kb = min(2 * kb, 64) if sl > 2 else kb
    return True, worst

# ---------------------------------------------------------------- TRI (Lemma K3)
def E3(v):
    tot = F(0)
    for mask in range(1, 8):
        L = 1; bits = 0
        for i in range(3):
            if mask >> i & 1: L = L * v[i] // math.gcd(L, v[i]); bits += 1
        tot += F((-1) ** (bits + 1), L)
    return tot

BETA = 12
def shape_table(beta=BETA):
    fr = sorted({F(b, a) for b in range(2, beta) for a in range(1, b) if math.gcd(a, b) == 1})
    out = {}
    for r1 in fr:
        for r2 in fr:
            for kind in range(3):
                if kind == 0: tri = (F(1), r1, r1 * r2)
                elif kind == 1:
                    if r2 <= r1: continue
                    tri = (F(1), r1, r2)
                else:
                    if r1 <= r2: continue
                    tri = (F(1), r1 / r2, r1)
                den = 1
                for x in tri: den = den * x.denominator // math.gcd(den, x.denominator)
                v = [int(x * den) for x in tri]; gg = math.gcd(math.gcd(v[0], v[1]), v[2]); v = tuple(x // gg for x in v)
                if v not in out: out[v] = v[2] * E3(v)
    lst = sorted(out.items(), key=lambda kv: (kv[1], kv[0]))
    large = 1 + (1 - F(1, beta)) + (1 - F(1, beta)) ** 2     # every b >= beta
    return lst, large
SHAPES, LARGE = shape_table()

def kappa(rho1, rho2):
    for v, val in SHAPES:
        if val >= LARGE: return LARGE, None
        if F(v[2], v[1]) <= rho2 and F(v[2], v[0]) <= rho1: return val, v
    return LARGE, None

def tri_ok(c, n):
    M = -((-c.numerator * n * n) // c.denominator)
    rho1 = F((2 * n - 1) * (n + 1), M); rho2 = F((2 * n - 1) * (n + 3), 2 * M)
    kap, v = kappa(rho1, rho2)
    ok_new = kap * M >= (n + 7) * (2 * n - 1)
    ok_old = 3 * M >= 2 * n * (n + 1) and 21 * M >= 16 * n * (n + 6)
    return ok_new or ok_old, (kap, v, ok_new, ok_old)

def cheap(c, n):
    M = -((-c.numerator * n * n) // c.denominator); N = n
    return {'S1': M * M >= 2 * N * (2 * N - 1) ** 2, 'Ch': M ** 3 >= (2 * N) ** 3 * (2 * N - 1) ** 2,
            'P2': M * M >= 32 * N * (2 * N - 1) ** 2}

def scan(c, lo, hi, g=1.01, bmax=64):
    last = {}
    for n in range(lo, hi + 1):
        for nm, v in cheap(c, n).items():
            if not v: last[nm] = n
        ok, info = tri_ok(c, n)
        if not ok: last['TRI'] = n
    # LOC with adaptive n-blocks
    n = lo; b = 1; worst = None; nblk = 0
    while n <= hi:
        n2 = min(hi, n + b - 1); ok, w = loc_block(c, n, n2, g); nblk += 1
        if ok:
            if b == 1 and (worst is None or w is not None and w[0] < worst[1][0]): worst = (n, w) if w else worst
            n = n2 + 1; b = min(2 * b, bmax)
        elif b == 1: last['LOC'] = n; n += 1
        else: b = max(1, b // 4)
    return last, nblk

if __name__ == "__main__":
    c = F(sys.argv[1]); lo, hi = int(sys.argv[2]), int(sys.argv[3]); g = float(sys.argv[4]) if len(sys.argv) > 4 else 1.01
    t0 = time.time(); last, nblk = scan(c, lo, hi, g)
    thr = {k: v + 1 for k, v in last.items()}
    print('c=%s scan [%d, %d]: last failure per condition %s; LOC blocks %d; %.1f s' % (c, lo, hi, last, nblk, time.time() - t0))
    allfail = max(last.values()) if last else None
    print('   counting row (S1,Ch,P2,TRI,LOC) holds on [%s, %d]; without S1/Ch/P2: [%s, %d]' % (
        (allfail + 1) if allfail else '<=%d' % lo, hi,
        (max([last.get('TRI', lo - 1), last.get('LOC', lo - 1)]) + 1), hi), flush=True)
