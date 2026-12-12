"""Per-d scan d=8..199: max C(d) (N=16)."""
import mpmath as mp
from bounds import C0_upper, lower_bound
worst = []
for d in range(8, 200):
    M = 1500 if d <= 9 else (600 if d <= 14 else 120)
    mu, W, RN = lower_bound(d, 16, C0_upper(d, M, 20 * M))
    t = mp.mpf(1) / (2 * d)
    C = (2 * d - 1 - t - 3 * t**2 - mu) / t**3
    worst.append((d, float(C)))
    assert C < 36, d
print('max C(d), 8<=d<=199:', max(worst, key=lambda x: x[1]))
print('first d with C<19:', next(d for d, c in worst if c < 19))
print('C nonincreasing:', all(worst[i][1] >= worst[i+1][1] for i in range(len(worst)-1)))
