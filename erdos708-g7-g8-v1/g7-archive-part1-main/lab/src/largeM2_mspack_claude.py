#!/usr/bin/env python3
"""largeM2_mspack_claude.py -- g(7), large-M lane 2 (Claude Opus 5.5 agent, 2026-11-28).  stdlib only.

Numerical checks for section 5 of notes/g7-largeM2-2026-11-claude.md (Lemma PK, Corollary LMP).

On NF-filtered sets outside Gamma_2 (generators of largeM_nfsample_claude), for every survivor:
  * cascade pair filter: some pair {x, z} with xz W'-packable at (6, 3), i.e. l3_zv_claude.kap_zk(xz, 6, M) <= 3
    (the Cascade Theorem forbids this in an h = 10 set; refereed);
  * cascade triple filter: some triple with kap_zk(xyz, 5, M) <= 4;
  * soundness of Lemma PK-a: whenever its explicit hypothesis holds for (x, z), kap_zk(xz, 6, M) must be <= 3
    (any violation is printed as PKVIOL and means the lemma or the code is wrong);
  * Corollary LMP: in survivors of the pair filter that contain a beta = 2 element, every beta <= 1 element has a
    prime of m(x) * s in (W, sigma] (checked, violations printed as LMPVIOL).

usage: largeM2_mspack_claude.py MODE MLO MHI MAXSETS TLIM SEED
"""
import sys, os, math, time, random, itertools
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import largeM_nfsample_claude as NFS
import l3_zv_claude as Z


def bigP(f):
    return max(f)


def pk_a_holds(x, fx, z, fz, M, sig):
    """Lemma PK-a hypothesis for z = s * p_i * p_j (beta = 2, p_i <= p_j band, s <= 6) and x != z:
    x s p_i <= C^2 and every prime of m(x) * s is <= C^2 / (x s p_i), C = M / 8."""
    band = sorted([p for p, e in fz.items() for _ in range(e) if sig < p < 7 * sig])
    if len(band) != 2:
        return None
    pi, pj = band
    s = z // (pi * pj)
    if s > 6:
        return None
    C2 = (M * M) // 64          # C^2 = M^2 / 64 (use exact rational comparisons below)
    lhs = x * s * pi
    if 64 * lhs > M * M:
        return False
    y = x // bigP(fx)
    primes = set(Z.fac(y * s)) if y * s > 1 else set()
    # p <= M^2 / (64 lhs)  <=>  64 lhs p <= M^2
    return all(64 * lhs * p <= M * M for p in primes)


def check(A, M, st):
    sig = math.sqrt(M / 7)
    F = {a: Z.fac(a) for a in A}
    beta = {a: sum(e for p, e in F[a].items() if sig < p < 7 * sig) for a in A}
    pair = False
    for x, z in itertools.combinations(A, 2):
        G = Z.mul([F[x], F[z]])
        k = Z.kap_zk(G, 6, M)
        if k <= 3:
            pair = True
        for (u, v) in ((x, z), (z, x)):
            if beta[v] == 2 and beta[u] <= 1:
                h = pk_a_holds(u, F[u], v, F[v], M, sig)
                if h:
                    st['pk_a_applies'] += 1
                    if k > 3:
                        st['PKVIOL'] += 1
                        print('PKVIOL', M, A, u, v, k)
    if pair:
        st['killed_pair'] += 1
        return
    trip = False
    for T in itertools.combinations(A, 3):
        if Z.kap_zk(Z.mul([F[t] for t in T]), 5, M) <= 4:
            trip = True
            break
    if trip:
        st['killed_triple'] += 1
        return
    st['survive_cascade'] += 1
    W = math.sqrt(M) / 156.8
    has2 = any(beta[a] == 2 for a in A)
    for a in A:
        if beta[a] <= 1:
            m = a // bigP(F[a])
            big = [p for p in Z.fac(m) if p > W] if m > 1 else []
            if has2 and not big:
                st['LMPVIOL'] += 1
                print('LMPVIOL', M, A, a)
    print('SURV', M, A, 'betas', [beta[a] for a in A])
    sys.stdout.flush()


def divlemma(N, lam, mu):
    """the greedy of the divisor lemma: a divisor u of N in [lam, mu] when every prime of N is <= mu / lam"""
    u = 1
    if u >= lam:
        return u
    for p, e in sorted(Z.fac(N).items()):
        for _ in range(e):
            u *= p
            if u >= lam:
                return u
    return None


def pieces_ok(M, pcs, h=6):
    """W' check of an explicit packing: composite pieces sorted descending need q_(i) <= M / (h + i); primes and 1
    are free.  Returns True iff the list is a valid W' packing at (h, len(pcs))."""
    comp = sorted([q for q in pcs if q > 1 and not NFS.isprime(q)], reverse=True)
    return all(q * (h + i + 1) <= M for i, q in enumerate(comp))


def unit(nt, seed):
    """soundness of the explicit packings of Lemmas PK-a, PK2, PK3 on random instances: whenever the hypothesis
    holds, (1) the explicit pieces multiply to xz and pass the W' caps, (2) kap_zk(xz, 6, M) <= 3."""
    rng = random.Random(seed)
    st = Counter()
    isp = NFS.isprime

    def rprime(lo, hi):
        while True:
            p = rng.randint(max(2, lo), max(2, hi))
            if isp(p):
                return p
    t0 = time.time()
    for _ in range(nt):
        M = rng.randint(10 ** 4, 10 ** 7)
        sig = math.sqrt(M / 7)
        # ---- PK-a: z = s p_i p_j, x arbitrary (random smooth-ish)
        s = rng.randint(1, 6)
        pi = rprime(int(sig) + 1, int(math.sqrt(M / s)))
        pj = rprime(pi, int(M / (s * pi)))
        z = s * pi * pj
        if z <= M:
            P = rprime(2, int(7 * sig))
            y = 1
            while y * P <= M and rng.random() < 0.85:
                y *= rng.choice((2, 2, 3, 3, 5, 7, 11, 13))
            if y > 1 and y * P > M:
                y //= max(Z.fac(y))
            x = P * y
            if x != z and P >= max(Z.fac(x)) and x > 1:
                lhs = x * s * pi
                C2 = M * M / 64.0
                prs = set(Z.fac(y * s)) if y * s > 1 else set()
                if lhs <= C2 and all(p <= C2 / lhs for p in prs):
                    st['pka_hyp'] += 1
                    lam, mu = y * s * pi / (M / 8.0), (M / 8.0) / P
                    u = divlemma(y * s, lam, mu)
                    v = (y * s) // u if u else None
                    ok = u is not None and pieces_ok(M, [P * u, pi * v, pj]) and P * u * pi * v * pj == x * z
                    k = Z.kap_zk(Z.mul([Z.fac(x), Z.fac(z)]), 6, M)
                    if not ok or k > 3:
                        st['PKA_VIOL'] += 1
                        print('PKA_VIOL', M, x, z, u, ok, k)
        # ---- PK2: x1 = P1 l t1, x2 = P2 l t2, l <= sigma
        l = rprime(7, int(sig))
        P1 = rprime(56, int(7 * sig))
        P2 = rprime(2, int(7 * sig))
        t1 = rng.randint(1, max(1, M // (P1 * l)))
        t2 = rng.randint(1, max(1, M // (P2 * l)))
        x1, x2 = P1 * l * t1, P2 * l * t2
        if x1 <= M and x2 <= M and x1 != x2:
            win = M * M * P1 / (56.0 * x1 * x2)
            prs = set(Z.fac(t1 * t2)) if t1 * t2 > 1 else set()
            if all(p <= win for p in prs) and 56 * x1 * x2 <= M * M * P1:
                st['pk2_hyp'] += 1
                lam, mu = 7.0 * l * l * t1 * t2 / M, M / (8.0 * P2)
                w = divlemma(t1 * t2, lam, mu)
                ok = w is not None and pieces_ok(M, [P1, l * l * (t1 * t2 // w), P2 * w])
                k = Z.kap_zk(Z.mul([Z.fac(x1), Z.fac(x2)]), 6, M)
                if not ok or k > 3:
                    st['PK2_VIOL'] += 1
                    print('PK2_VIOL', M, x1, x2, w, ok, k)
        # ---- PK3: x, z with every prime of xz <= sqrt(M)/27 (M >= 729)
        bnd = int(math.sqrt(M) / 27)
        if bnd >= 2:
            def rsm():
                v = 1
                while True:
                    q = rprime(2, bnd)
                    if v * q > M:
                        return v
                    v *= q
                    if v > M / 7 and rng.random() < 0.5:
                        return v
            x, z = rsm(), rsm()
            if x != z and x > 1 and z > 1:
                st['pk3_hyp'] += 1
                k = Z.kap_zk(Z.mul([Z.fac(x), Z.fac(z)]), 6, M)
                if k > 3:
                    st['PK3_VIOL'] += 1
                    print('PK3_VIOL', M, x, z, k)
    print('# unit %d trials seed %d: %s (%.1f s, cpu %.1f s)' % (nt, seed, dict(sorted(st.items())),
                                                                 time.time() - t0, time.process_time()))


def main():
    if sys.argv[1] == 'unit':
        unit(int(sys.argv[2]), int(sys.argv[3]))
        return
    mode, mlo, mhi, maxsets, tlim, seed = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), \
        float(sys.argv[5]), int(sys.argv[6])
    st = Counter()
    rng = random.Random(seed)
    t0 = time.time()

    def hook(A, M):
        check(A, M, st)
        return 7, 0          # the real DP is not needed here (stats 'H7' below are placeholders)
    NFS.staged = hook
    isp = NFS.isprime
    while time.time() - t0 < tlim and st['sets'] < maxsets:
        Mt = rng.randint(mlo, mhi)
        sig = math.sqrt(Mt / 7)
        if mode == 'fano':
            c = [p for p in range(7, int(1.6 * Mt ** (1 / 3)) + 1) if isp(p) and p > 0.5 * Mt ** (1 / 3)]
            ex = rng.sample(c, min(len(c), rng.randint(4, 6)))
        elif mode == 'smooth':
            c = [p for p in range(7, int(sig) + 1) if isp(p)]
            ex = rng.sample(c, min(len(c), rng.randint(0, 2)))
        elif mode == 'mixed':
            c = [p for p in range(int(sig) + 1, int(7 * sig)) if isp(p)]
            ex = rng.sample(c, min(len(c), rng.randint(1, 3)))
        else:
            c1 = [p for p in range(max(7, int(sig / 7)), int(sig) + 1) if isp(p)]
            c2 = [p for p in range(int(sig) + 1, int(7 * sig)) if isp(p)]
            ex = rng.sample(c1, min(len(c1), rng.randint(1, 2))) + rng.sample(c2, min(len(c2), rng.randint(1, 3)))
        pool = [2, 3, 5] + sorted(ex)
        Ms = [x for x in NFS.smooth_upto(pool, int(Mt * 1.3)) if Mt * 0.77 <= x and not isp(x)]
        rng.shuffle(Ms)
        NFS.run(pool, Ms[:3], maxsets, max(1.0, tlim - (time.time() - t0)), st, mode)
    st.pop('H7', None)
    st.pop('stage0', None)
    print('# mspack %s M in [%d, %d] seed %d: %s (%.1f s, cpu %.1f s)' % (
        mode, mlo, mhi, seed, dict(sorted(st.items())), time.time() - t0, time.process_time()))


if __name__ == '__main__':
    main()
