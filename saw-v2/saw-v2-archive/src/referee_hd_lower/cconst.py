"""C(d) := (2d-1-1/(2d)-3/(2d)^2 - mu_lower(d)) * (2d)^3 for the referee bound (N=16)."""
import mpmath as mp
from bounds import C0_upper, lower_bound
import sys
N = 16
ds = [7, 8, 9, 10, 11, 12, 14, 16, 20, 25, 30, 40, 50, 65, 80, 100, 150, 200, 300, 500, 1000]
for d in ds:
    M = 3000 if d == 7 else (1500 if d <= 9 else (600 if d <= 14 else 150))
    Cu = C0_upper(d, M) if d <= 300 else None
    if Cu is None:
        mp.mp.dps = 50
        # large d: exact head via mpmath series of p_{2m}, m<=12, tail via m!/d^m
        Cu = mp.mpf(0)
        x = [mp.mpf(1) / mp.factorial(k) ** 2 for k in range(13)]
        poly = [mp.mpf(1)] + [mp.mpf(0)] * 12
        for _ in range(d):
            poly = [sum(poly[i] * x[k - i] for i in range(k + 1)) for k in range(13)]
        for m in range(13):
            Cu += mp.factorial(2 * m) * poly[m] / mp.mpf(2 * d) ** (2 * m)
        Cu += sum(mp.factorial(m) / mp.mpf(d) ** m for m in range(13, 60)) * (1 + mp.mpf('1e-30'))
    mu, W, RN = lower_bound(d, N, Cu)
    t = mp.mpf(1) / (2 * d)
    C = (2 * d - 1 - t - 3 * t**2 - mu) / t**3
    print(d, mp.nstr(mu, 15), 'C(d) =', mp.nstr(C, 8), flush=True)
