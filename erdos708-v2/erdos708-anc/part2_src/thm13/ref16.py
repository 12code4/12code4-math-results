# hall16 second checker (written from the formulas in notes.md, not from dm.py/dmk.py): Prop D_m' with
# k_max = n + Dk, 60-digit Decimal.  Returns also the margins so that near-ties are visible.
#  (J)  1/T + (m'(m'-1)/3)/T^2 + kmax w^2 + (2m'-1) w/T + m'(m'-1)/(T^2 kmin) + (kmax/(2n))(1 + 1/s + m'/(T kmin))^2 < 1
#  (Q)  2^(m'-1) (Y/sqrt(s) + sqrt(Y)) <= (1 - th(Y)) dlt sqrt(M),  th(Y) < 1,  Y = (T kmax - Lmin)(1 + 1/s) > 0
#  M = c n^2, s = sqrt(M/kmax), kmin = M/(2n-1), Lmin = m'(kmin - 1), w = ((1+1/s)/M)^(1/3), tau = M/(2n),
#  th(Y) = tau (Y - tau)/(2M) (Y >= 2 tau) else Y^2/(8M), dlt = prod of (1 - 1/p) over the first m' primes.
# usage: ref16.py mp Dk c n0 Tstar  -> pass at (n0, T*)? and n0-1 fails for every T = 2.00..6.00 step 0.01?
import sys
from decimal import Decimal, getcontext
getcontext().prec = 60
def Dq(s):
    if '/' in s: a, b = s.split('/'); return Decimal(a) / Decimal(b)
    return Decimal(s)
PRIMES = [2, 3, 5, 7, 11, 13]
def margins(mp, Dk, c, n, T):
    n = Decimal(n); M = c * n * n; kmax = n + Dk; kmin = M / (2 * n - 1); Lmin = mp * (kmin - 1); tau = M / (2 * n)
    s = (M / kmax).sqrt(); w = ((1 + 1 / s) / M) ** (Decimal(1) / 3)
    J = (1 / T + Decimal(mp * (mp - 1)) / 3 / (T * T) + kmax * w * w + (2 * mp - 1) * w / T
         + Decimal(mp * (mp - 1)) / (T * T * kmin) + (kmax / (2 * n)) * (1 + 1 / s + mp / (T * kmin)) ** 2)
    Y = (T * kmax - Lmin) * (1 + 1 / s)
    if Y <= 0: return None
    th = tau * (Y - tau) / (2 * M) if Y >= 2 * tau else Y * Y / (8 * M)
    dlt = Decimal(1)
    for p in PRIMES[:mp]: dlt *= 1 - Decimal(1) / p
    lhs = Decimal(2) ** (mp - 1) * (Y / s.sqrt() + Y.sqrt()); rhs = (1 - th) * dlt * M.sqrt()
    return 1 - J, 1 - th, rhs - lhs
def ok(mp, Dk, c, n, T):
    m = margins(mp, Dk, c, n, T)
    return m is not None and m[0] > 0 and m[1] > 0 and m[2] >= 0
if __name__ == "__main__":
    mp, Dk = int(sys.argv[1]), int(sys.argv[2]); c = Dq(sys.argv[3]); n0 = int(sys.argv[4]); Ts = Dq(sys.argv[5])
    grid = [Decimal(200 + i) / 100 for i in range(401)]
    p = ok(mp, Dk, c, n0, Ts); f = not any(ok(mp, Dk, c, n0 - 1, T) for T in grid)
    print('ref16 D%d kmax=n+%d c %s n0 %d T* %s | pass at n0: %s margins %s | n0-1 fails for all 401 T: %s'
          % (mp, Dk, sys.argv[3], n0, sys.argv[5], p, [float(x) for x in margins(mp, Dk, c, n0, Ts)], f), flush=True)
