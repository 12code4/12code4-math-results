# hall16 (dmk.py = hall15's dm.py with k_max = n + Dk instead of n + 1; nothing else changed).
# Used for Prop L2 (l = 2, D <= 3: Dk = 3) and Prop L1' below 1/2 (Dk = 1).
# hall15: Prop Dm' (m' = |V_min| = 3 or 4 antichain values, l <= 1 so k <= n+1, D <= 1) in real form, exact.
# (Jm)  1/T + (m'(m'-1)/3)/T^2 + kmax w^2 + (2m'-1) w/T + m'(m'-1)/(T^2 kmin) + (kmax/2n)(1 + 1/sig + m'/(T kmin))^2 < 1
# (Qm)  (u/2)(Yh/sqrt(sig) + sqrt(Yh)) <= (1 - theta(Yh)) delta sqrt(M), theta < 1,  u = 2^m', delta = prod_{j<=m'}(1-1/p_j)
#       Yh = (T kmax - Lmin)(1 + 1/sig), Lmin = m'(M/(2n-1) - 1), kmax = n+1, kmin = M/(2n-1), sig = sqrt(M/kmax),
#       w = cbrt((1 + 1/sig)/M), theta(Y) = tau(Y - tau)/(2M) if Y >= 2 tau else Y^2/(8M), tau = M/(2n), M = c n^2.
# m' = 3 is exactly Theorem 11's (J7), (Q3).  Exact Fractions, integer roots at scale 10^40, directed rounding:
# pass(...) rounds every quantity against the claim, fail(...) in its favour (certified failure).
# usage: dm.py mp c [c ...]   -> least n0 (bisection on certified pass, min over T grid 3.00..6.00 step 0.01),
#                                certified failure at n0-1 for all grid T, spot passes at n0+1, n0+7, 2n0, 10n0, 1000n0.
import sys
from fractions import Fraction as F
from math import isqrt
S = 10 ** 40
def fl(x): return x.numerator // x.denominator
def sq(x, up): r = isqrt(fl(x * S * S)); return F(r + 1, S) if up else F(r, S)
def icb(N):
    lo, hi = 0, 1
    while hi ** 3 <= N: hi *= 2
    while hi - lo > 1:
        m = (lo + hi) // 2
        if m ** 3 <= N: lo = m
        else: hi = m
    return lo
def cb(x, up): r = icb(fl(x * S ** 3)); return F(r + 1, S) if up else F(r, S)
PR = [2, 3, 5, 7, 11]
def params(mp):
    d = F(1)
    for p in PR[:mp]: d *= 1 - F(1, p)
    return F(mp * (mp - 1), 3), 2 * mp - 1, mp * (mp - 1), mp, 2 ** mp, d
def conds(n, c, T, mp, fav, Dk=1):
    P2, L1, C0, WX, u, delta = params(mp)
    M = c * n * n; kmax = n + Dk; kmin = M / (2 * n - 1); Lmin = mp * (M / (2 * n - 1) - 1); tau = M / (2 * n)
    sig = sq(M / kmax, fav); inv = 1 / sig
    om = cb((1 + inv) / M, not fav)
    J = 1 / T + P2 / T ** 2 + kmax * om * om + L1 * om / T + C0 / (T * T * kmin) + (F(kmax) / (2 * n)) * (1 + inv + WX / (T * kmin)) ** 2
    Y = (T * kmax - Lmin) * (1 + inv)
    th = tau * (Y - tau) / (2 * M) if Y >= 2 * tau else Y * Y / (8 * M)
    lhs = F(u, 2) * (Y / sq(sig, fav) + (sq(Y, not fav) if Y > 0 else 0))
    rhs = (1 - th) * delta * sq(M, fav)
    return J, th, lhs, rhs, Y
def cpass(n, c, T, mp, Dk=1):
    J, th, lhs, rhs, Y = conds(n, c, T, mp, False, Dk); return J < 1 and Y > 0 and th < 1 and lhs <= rhs
def cfail(n, c, T, mp, Dk=1):
    J, th, lhs, rhs, Y = conds(n, c, T, mp, True, Dk); return J >= 1 or th >= 1 or lhs > rhs or Y <= 0
GRID = [F(200 + i, 100) for i in range(401)]   # hall16: grid 2.00..6.00 (401 T)
def nR(c, T, mp, Dk=1, hi=10 ** 15):
    if not cpass(hi, c, T, mp, Dk): return None
    lo = 2
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if cpass(mid, c, T, mp, Dk): hi = mid
        else: lo = mid
    return hi
if __name__ == "__main__":
    mp = int(sys.argv[1]); Dk = int(sys.argv[2])
    for cs in sys.argv[3:]:
        c = F(cs); best = None
        for T in GRID:
            r = nR(c, T, mp, Dk)
            if r is not None and (best is None or r < best[0]): best = (r, T)
        n0, Ts = best
        f = all(cfail(n0 - 1, c, T, mp, Dk) for T in GRID)
        sp = all(cpass(x, c, Ts, mp, Dk) for x in (n0 + 1, n0 + 7, 2 * n0, 10 * n0, 1000 * n0))
        print('D%d kmax=n+%d c %s n0 %d T* %s | certified fail at n0-1 for all 401 grid T: %s | spot: %s' % (mp, Dk, c, n0, Ts, f, sp), flush=True)
