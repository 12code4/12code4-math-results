# below23: [heuristic] size of the open list below n0 for the band c_lo <= M/n^2 < c_hi.
# Model: (n, M) is open iff M is GS-feasible (lab's gscore.is_gs, read-only) and n < N(M/n^2), where N(c') is the band
# threshold (max over rows) interpolated linearly in c' between the grid values passed on the command line.  This is
# an upper-type estimate: per-type closure at the exact (n, M) (as in S24/S30 work lists) closes somewhat more.
# GS density is estimated per sampled n from SAMP random M in the band (seeded); open count = density * #M with n < N.
# usage: est_open.py c_lo c_hi "c1:N1,c2:N2,..." [SAMP]
import sys, random, bisect
sys.dont_write_bytecode = True
sys.path.insert(0, '/path/to/erdos-708/src/hall_dec3')
from gscore import is_gs, primes_upto
clo, chi = float(sys.argv[1]), float(sys.argv[2])
tab = sorted((float(a), float(b)) for a, b in (x.split(':') for x in sys.argv[3].split(',')))
SAMP = int(sys.argv[4]) if len(sys.argv) > 4 else 1500
def N(cp):
    cs = [a for a, _ in tab]
    if cp <= cs[0]: return tab[0][1]
    if cp >= cs[-1]: return tab[-1][1]
    i = bisect.bisect_right(cs, cp) - 1; (a, x), (b, y) = tab[i], tab[i + 1]
    return x + (y - x) * (cp - a) / (b - a)
nmax = int(max(N(clo), N(chi))) + 1
ns = sorted(set([20, 40, 60, 100, 150] + [int(nmax * f) for f in (0.2, 0.35, 0.5, 0.65, 0.8, 0.9, 0.97)] + [nmax]))
rng = random.Random(708); rows = []
for n in ns:
    if n < 15: continue
    Mlo, Mhi = int(clo * n * n) + 1, int(chi * n * n)
    if Mhi < Mlo: continue
    r = 2 * n - 2; ps = primes_upto(r)
    Ms = range(Mlo, Mhi + 1) if Mhi - Mlo + 1 <= SAMP else [rng.randint(Mlo, Mhi) for _ in range(SAMP)]
    dens = sum(1 for M in Ms if is_gs(M, M, r, ps)) / len(Ms)
    nopen_M = sum(1 for M in range(Mlo, Mhi + 1, max(1, (Mhi - Mlo) // 4000)) if n < N(M / (n * n)))
    frac = nopen_M / len(range(Mlo, Mhi + 1, max(1, (Mhi - Mlo) // 4000)))
    est = dens * frac * (Mhi - Mlo + 1)
    rows.append((n, dens, frac, est)); print('n=%d  GS density %.3f  open fraction (model) %.3f  open pairs ~ %.0f' % (n, dens, frac, est), flush=True)
s = sum((a[3] + b[3]) / 2 * (b[0] - a[0]) for a, b in zip(rows, rows[1:]))
print('band [%.4f, %.4f): trapezoid estimate of open (n, M) for n in [%d, %d]: %.3g' % (clo, chi, rows[0][0], rows[-1][0], s))
