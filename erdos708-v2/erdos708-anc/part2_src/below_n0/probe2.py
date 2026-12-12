# hall19 probe 2 (NOT a proof run): fast version of the |V| <= 2 data certificate of probe.py.
# Per feasible (n, M):  Phi1 = min_R [sum_R (lmin_i - mu_i) - sum_{i<j in R} o_ij],  Phi2 = min_R [sum_R lmin_i - sum o_ij]
#   (two min cuts per (n, M); lmin_i = floor(M/b_i) - |V| ceil(M/(2 b_i)) is a lower bound of |S_i \ U_V| for every
#    V with |V| <= 2 small values, because v does not divide b_i, so lcm(b_i, v) >= 2 b_i)
# then every V (empty, single, pair of eligible small values) is certified if
#   U0(V) - dem_G(V) + Phi1 >= 0   or   U0(V) - (n + E2(V)) + Phi2 >= 0,
# vectorised over all pairs with numpy; V that fail both go to the per-V min cut of probe.py (counted here).
import sys, time
import numpy as np
from math import gcd
import gsfast, gscore
from probe import min_submod, cdiv
def lcm(a, b): return a // gcd(a, b) * b
def run(n, M):
    t0 = time.time(); r = 2 * n - 2; ps = gscore.primes_upto(r)
    G = gsfast.gs(n, M)
    if not G or G[-1] != M: return dict(n=n, M=M, feasible=False)
    tG = time.time() - t0
    d1 = {}; big = {}; e2set = set(); E2tot = 0
    for a in G:
        b, c = gsfast.pieces(n, M, a, ps)
        if b >= 2 * n: big[b] = big.get(b, 0) + 1; continue
        h = [x for x in (b, c) if 2 * n * x > M]
        for x in h: d1[x] = d1.get(x, 0) + 1
        if len(h) == 2: e2set.add((min(h), max(h))); E2tot += 1
    kmax = n + min(n, E2tot)
    sv = np.array(sorted(v for v in d1 if M // v <= kmax - 1), dtype=np.int64)
    bv = sorted(b for b in big if M // b <= kmax - 1)
    mu = [min(big[b], n) for b in bv]
    o = {}
    for i in range(len(bv)):
        for j in range(i + 1, len(bv)):
            o[(i, j)] = cdiv(M, lcm(bv[i], bv[j]))
    res = {}
    for q in (0, 1, 2):
        lmin = [M // b - q * cdiv(M, 2 * b) for b in bv]
        res[q] = (min_submod([lmin[i] - mu[i] for i in range(len(bv))], o), min_submod(lmin, o))
    t1 = time.time()
    Lv = M // sv; D1 = np.array([d1[int(v)] for v in sv]); sq = np.array([(int(v), int(v)) in e2set for v in sv])
    # empty V: U0 = 0, dem = 0
    fail = 0
    if not (res[0][0] >= 0 or -n + res[0][1] >= 0): fail += 1
    ok1 = (Lv - D1 + res[1][0] >= 0) | (Lv - (n + sq) + res[1][1] >= 0)
    fail += int((~ok1).sum())
    s = len(sv); g = np.gcd.outer(sv, sv); l = np.outer(sv, sv) // g
    U0 = Lv[:, None] + Lv[None, :] - (-(-M // l))
    dem = D1[:, None] + D1[None, :]
    pe = np.zeros((s, s), dtype=np.int64)
    idx = {int(v): i for i, v in enumerate(sv)}
    for (a, b) in e2set:
        if a in idx and b in idx and a != b: pe[idx[a], idx[b]] = pe[idx[b], idx[a]] = 1
    e2 = pe + sq[:, None] + sq[None, :]
    ok2 = (U0 - dem + res[2][0] >= 0) | (U0 - (n + e2) + res[2][1] >= 0)
    iu = np.triu_indices(s, 1)
    fail += int((~ok2[iu]).sum())
    return dict(n=n, M=M, G=len(G), small=s, big=len(bv), Phi=res, pairs=len(iu[0]), fail_fast=fail,
                tG=round(tG, 2), tCert=round(time.time() - t1 + (t1 - t0 - tG), 2))
if __name__ == '__main__':
    a = sys.argv[1:]
    for arg in a:
        n, f = arg.split(':'); n = int(n); M = int(float(f) * n * n)
        while not gscore.is_gs(M, M, 2 * n - 2, gscore.primes_upto(2 * n - 2)): M += 1
        print(run(n, M), flush=True)
