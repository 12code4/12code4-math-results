"""Guards for Lemma E / Lemma HS-G / HS4G on real GS(M; 2n-2) data (exact integers).

G1  GS(M;2n-2) (repo definition, ../gscore.py) is contained in G*(M) (Lemma GS form).
G2  Lemma E(d0): for a in GS, every divisor d0 | a with d0 < lam_a and d0^3 <= tau has
    lam_a^2 > d0*tau, i.e. 2n((2n-1)a)^2 > d0*M^3.  (d0 = 2: Lemma E.)
G3  Lemma HS-G end to end, random 4-antichains V_min of real small values (V = all real small
    values that are multiples of V_min), lcm(V_min) <= LCAP: whenever |U0_V \ G*| >= 1 + 7,
    max demand (A = all of GS, D_A <= 1) <= exact min over all windows |U_V cap I|.
    Also checks the two links: demand <= |U0 cap GS| + 1 and min window >= |U0| - 7.
G4  Exact window loss |U0_V| - min_I |U_V cap I| for the same sets (histogram).
Usage: python3 g_hs4.py c_lo c_hi nlist samples_per_M Msteps seed
"""
import sys, os, random
from math import gcd
from fractions import Fraction
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from gscore import gs_list, primes_upto, factor, divisors  # read-only import
from hs4cert import in_gstar, spf_table

LCAP = 3_000_000


def lcm(a, b):
    return a // gcd(a, b) * b


def pieces(a, n, M, ps):
    ds = sorted(divisors(factor(a, ps)))
    beta = next(d for d in ds if 2 * n * d > M)
    c = a // beta
    hp = [beta] + ([c] if 2 * n * c > M else [])
    return hp


def min_window(Vmin, M):
    L = 1
    for v in Vmin:
        L = lcm(L, v)
    N = L + M
    mark = bytearray(N + 1)
    for v in Vmin:
        mark[v::v] = b"\x01" * len(range(v, N + 1, v))
    # prefix sums
    pre = [0] * (N + 1)
    s = 0
    for i in range(1, N + 1):
        s += mark[i]
        pre[i] = s
    best = min(pre[y + M] - pre[y] for y in range(0, L))
    return best, pre[M]


def antichain(vs):
    return all(not (a != b and b % a == 0) for a in vs for b in vs)


def main():
    clo, chi = Fraction(sys.argv[1]), Fraction(sys.argv[2])
    nlist = [int(x) for x in sys.argv[3].split(",")]
    samples, msteps, seed = int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
    rng = random.Random(seed)
    cnt = dict(G1=0, G2=0, G3=0, G3hyp=0, G4=0)
    fail = dict(G1=0, G2=0, G3=0, G3a=0, G3b=0)
    hist = {}
    minslack = None
    for n in nlist:
        r = 2 * n - 2
        spf = spf_table(max(4 * n * n, 10))
        ps = primes_upto(max(r, 2))
        Ms = sorted({int(clo * n * n + (chi - clo) * n * n * Fraction(i, max(msteps - 1, 1))) for i in range(msteps)})
        for M in Ms:
            if M < 4 * n:
                continue
            GS = gs_list(M, r)
            GSset = set(GS)
            small = {}
            for a in GS:
                cnt["G1"] += 1
                if not in_gstar(a, n, M, spf):
                    fail["G1"] += 1
                    print("G1 FAIL", n, M, a)
                for d0 in divisors(factor(a, ps)):
                    if d0 * M < (2 * n - 1) * a and 2 * n * d0 ** 3 <= M:  # d0 < lam, d0^3 <= tau
                        cnt["G2"] += 1
                        if not 2 * n * ((2 * n - 1) * a) ** 2 > d0 * M ** 3:
                            fail["G2"] += 1
                            print("G2 FAIL", n, M, a, d0)
                hp = pieces(a, n, M, ps)
                small[a] = [h for h in hp if h < 2 * n]
            SV = sorted({h for a in small for h in small[a]})
            if len(SV) < 4:
                continue
            tries = 0
            got = 0
            while got < samples and tries < 50 * samples:
                tries += 1
                Vmin = sorted(rng.sample(SV, 4))
                if not antichain(Vmin):
                    continue
                L = 1
                for v in Vmin:
                    L = lcm(L, v)
                if L > LCAP:
                    continue
                got += 1
                V = {w for w in SV if any(w % v == 0 for v in Vmin)}
                N1 = N2 = 0
                for a, hs in small.items():
                    k = sum(1 for h in hs if h in V)
                    if k == 1:
                        N1 += 1
                    elif k == 2:
                        N2 += 1
                dem = N1 + (2 if N2 else 0)          # D_A <= 1, |A| uncapped
                U0 = [x for x in range(1, M + 1) if any(x % v == 0 for v in Vmin)]
                inGS = sum(1 for x in U0 if x in GSset)
                spare = sum(1 for x in U0 if not in_gstar(x, n, M, spf))
                mw, u0 = min_window(Vmin, M)
                assert u0 == len(U0)
                loss = u0 - mw
                cnt["G4"] += 1
                hist[loss] = hist.get(loss, 0) + 1
                if dem > inGS + 1:
                    fail["G3a"] += 1
                    print("G3a FAIL", n, M, Vmin)
                if loss > 7:
                    fail["G3b"] += 1
                    print("G3b FAIL", n, M, Vmin, loss)
                cnt["G3"] += 1
                if spare >= 8:
                    cnt["G3hyp"] += 1
                    sl = mw - dem
                    minslack = sl if minslack is None else min(minslack, sl)
                    if dem > mw:
                        fail["G3"] += 1
                        print("G3 FAIL", n, M, Vmin, dem, mw)
        print("n=%d done" % n, flush=True)
    print("counts", cnt)
    print("failures", fail)
    print("window-loss histogram (4-antichains)", dict(sorted(hist.items())))
    print("least slack (min window - demand) where |U0 minus G*| >= 8:", minslack)


if __name__ == "__main__":
    main()
