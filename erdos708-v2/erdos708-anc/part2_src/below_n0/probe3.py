# hall19 probe 3 (NOT a proof run): per-V certificate for |V| <= 2 with the big classes handled by
#  Case A (Cauchy-Schwarz with the R-independent overlap total O_B):  U0 + X^2/(X + O_B) >= n + e2  for X >= X*
#  Case B (Bonferroni + min cut, Lagrangian eta on the constraint sum_R l_i^+ < X*, theta mixing the two caps).
# Runs the WORST pairs only (smallest U0 - min(dem, n+e2)), to time it and see whether it certifies.
import sys, time, math
from math import gcd
from fractions import Fraction as F
import gsfast, gscore
from probe import min_submod, cdiv
def lcm(a, b): return a // gcd(a, b) * b
def setup(n, M):
    r = 2 * n - 2; ps = gscore.primes_upto(r); G = gsfast.gs(n, M); assert G[-1] == M
    d1 = {}; big = {}; e2set = set(); E2tot = 0
    for a in G:
        b, c = gsfast.pieces(n, M, a, ps)
        if b >= 2 * n: big[b] = big.get(b, 0) + 1; continue
        h = [x for x in (b, c) if 2 * n * x > M]
        for x in h: d1[x] = d1.get(x, 0) + 1
        if len(h) == 2: e2set.add((min(h), max(h))); E2tot += 1
    kmax = n + min(n, E2tot)
    sv = sorted(v for v in d1 if M // v <= kmax - 1)
    bv = sorted(b for b in big if M // b <= kmax - 1)
    mu = [min(big[b], n) for b in bv]
    o = {(i, j): cdiv(M, lcm(bv[i], bv[j])) for i in range(len(bv)) for j in range(i + 1, len(bv))}
    OB = 2 * sum(o.values())
    return dict(n=n, M=M, d1=d1, e2set=e2set, sv=sv, bv=bv, mu=mu, o=o, OB=OB)
def certV(S, V, thetas=(F(0), F(1, 2), F(1)), etas=(F(0), F(1, 8), F(1, 4), F(1, 2), F(1))):
    n, M, bv, mu, o, OB = S['n'], S['M'], S['bv'], S['mu'], S['o'], S['OB']
    d1, e2set = S['d1'], S['e2set']
    if len(V) == 1: U0 = M // V[0]
    else: U0 = M // V[0] + M // V[1] - cdiv(M, lcm(V[0], V[1]))
    dem = sum(d1[v] for v in V)
    e2 = sum(1 for v in V if (v, v) in e2set) + (1 if len(V) == 2 and (V[0], V[1]) in e2set else 0)
    cap = n + e2
    if U0 >= min(dem, cap): base_ok = True
    else: base_ok = False
    l = [M // b - sum(cdiv(M, lcm(b, v)) for v in V) for b in bv]
    lp = [max(0, x) for x in l]
    # X*: least X with U0 + X^2/(X+OB) >= cap
    need = cap - U0
    if need <= 0: Xs = 0
    else:
        Xs = (need + math.sqrt(need * need + 4 * need * OB)) / 2; Xs = math.ceil(Xs) + 1
    for th in thetas:
        for et in etas:
            den = th.denominator * et.denominator
            a = [int(((l[i] - th * mu[i]) + et * lp[i]) * den) for i in range(len(bv))]
            oo = {k: w * den for k, w in o.items()}
            k0 = th * (U0 - dem) + (1 - th) * (U0 - cap) - et * Xs
            if F(min_submod(a, oo), den) + k0 >= 0: return True, base_ok
    return False, base_ok
if __name__ == '__main__':
    n, M, top = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    while not gscore.is_gs(M, M, 2 * n - 2, gscore.primes_upto(2 * n - 2)): M += 1
    t = time.time(); S = setup(n, M); ts = time.time() - t
    sv, d1, e2set = S['sv'], S['d1'], S['e2set']
    cand = []
    for i in range(len(sv)):
        v = sv[i]; cand.append(((M // v) - min(d1[v], n + 1), (v,)))
        for j in range(i + 1, len(sv)):
            w = sv[j]; U0 = M // v + M // w - cdiv(M, lcm(v, w))
            cand.append((U0 - min(d1[v] + d1[w], n + 3), (v, w)))
    cand.sort()
    t = time.time(); res = [(c, V, certV(S, V)) for c, V in cand[:top]]; tc = time.time() - t
    nf = sum(1 for c, V, r in res if not r[0])
    print('n=%d M=%d big=%d OB=%d small=%d | worst %d V: %d not certified | setup %.1fs, %.3fs per V | worst slack %s'
          % (n, M, len(S['bv']), S['OB'], len(sv), top, nf, ts, tc / max(1, top), [(c, V, r) for c, V, r in res[:3]]), flush=True)
    print('   number of V with negative small-value slack (need big-class part):', sum(1 for c, V in cand if c < 0), 'of', len(cand))
