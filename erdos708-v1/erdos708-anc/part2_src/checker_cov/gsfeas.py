# Checker (independent of the authors' code): GS-feasibility of (n, M) from the definition.
#
# Definition (notes/entry-draft-g7.md, Lemma GS and its preamble): d in [2, M] is gap-smooth for (M, r) iff d is NOT
# W'-packable at (r, 2), where "W'-packable at (r, k)" means d | q_1...q_s p_1...p_m with s + m <= k, the q's sorted
# decreasingly with q_(i) <= M/(r+i), the p's arbitrary primes.  Since d | product iff d splits as a product of
# divisors of the factors, for k = 2 this is: d <= M/(r+1); or d = p*x with p prime and x <= M/(r+1) (x = 1 allowed);
# or d = x*y with x >= y, x <= M/(r+1), y <= M/(r+2) (q's sorted); or d = p1*p2 (two primes).
# (n, M) is GS-feasible iff M in GS(M; 2n-2) (A must contain M, and every element of A is gap-smooth: Theorem SR).
# No consequence of Lemma GS (smoothness, Omega >= 3) is used as a shortcut: only the definition.
import sys


def spf_table(N):
    spf = list(range(N + 1))
    i = 2
    while i * i <= N:
        if spf[i] == i:
            for j in range(i * i, N + 1, i):
                if spf[j] == j:
                    spf[j] = i
        i += 1
    return spf


class GS:
    def __init__(self, N):
        self.N = N
        self.spf = spf_table(N)

    def isprime(self, x):
        return x >= 2 and self.spf[x] == x

    def divisors(self, d):
        ds = [1]
        x = d
        while x > 1:
            p = self.spf[x]
            e = 0
            while x % p == 0:
                x //= p
                e += 1
            ds = [a * p ** j for a in ds for j in range(e + 1)]
        return sorted(ds)

    def packable(self, d, M, r):
        """W'-packable at (r, 2): exhaustive over all factorizations d = a*b (a, b >= 1)."""
        cap1 = lambda x: x * (r + 1) <= M      # x <= M/(r+1)
        cap2 = lambda x: x * (r + 2) <= M      # x <= M/(r+2)
        for a in self.divisors(d):
            b = d // a
            # pieces a, b; a piece equal to 1 is no piece at all
            pieces = [x for x in (a, b) if x > 1]
            if len(pieces) == 0:
                continue
            # assign each piece to "prime (uncapped)" or "q (capped)"; q's sorted decreasingly get caps 1, 2
            for mask in range(1 << len(pieces)):
                ok = True
                qs = []
                for i, x in enumerate(pieces):
                    if mask >> i & 1:
                        if not self.isprime(x):
                            ok = False
                            break
                    else:
                        qs.append(x)
                if not ok:
                    continue
                qs.sort(reverse=True)
                if len(qs) >= 1 and not cap1(qs[0]):
                    continue
                if len(qs) >= 2 and not cap2(qs[1]):
                    continue
                return True
        return False

    def is_gs(self, d, M, r):
        return not self.packable(d, M, r)


def ceil_div(a, b):
    return -((-a) // b)


BANDS = {'065': ((13, 20), (2, 3)), '060': ((3, 5), (13, 20))}


def band_range(band, n):
    (a, b), (c, d) = BANDS[band]
    Mlo = ceil_div(a * n * n, b)            # least M with M >= (a/b) n^2
    Mhi = ceil_div(c * n * n, d) - 1        # largest M with M < (c/d) n^2
    assert b * Mlo >= a * n * n and b * (Mlo - 1) < a * n * n
    assert d * Mhi < c * n * n and d * (Mhi + 1) >= c * n * n
    return Mlo, Mhi


if __name__ == '__main__':
    # usage: gsfeas.py band nlo nhi  -> prints "n M" for every GS-feasible M in the band
    band, nlo, nhi = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    g = GS(band_range(band, nhi)[1] + 10)
    for n in range(nlo, nhi + 1):
        Mlo, Mhi = band_range(band, n)
        for M in range(Mlo, Mhi + 1):
            if g.is_gs(M, M, 2 * n - 2):
                print(n, M)
