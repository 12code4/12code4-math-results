#!/usr/bin/env python3
"""largeM3_xcheck_claude.py -- independent cross-check of largeM3_ms_claude 'mid' (Claude Opus 5.5, 2026-11-28).

For each sampled M: recompute, with trial-division factorisation and the refereed kap_zk of l3_zv_claude (no code
shared with largeM3_ms_claude except the definition of 'structured'):
  Z'(M) = { y in (M/7, M) : y composite, (7-smooth)*(<= 2 band primes), kap_zk(y*M, 6, M) > 3 }
and, if beta(M) = 2, the beta <= 1 part of Z'(M) (the 'seeds').  Compare with largeM3_ms_claude.check_M's sets.
Also, independently of the structure lemma: count y in (M/7, M) composite that are NOT structured but survive the
pair test with M and satisfy NF5 (primes >= 7 below 7 sigma) -- informational only.
usage: largeM3_xcheck_claude.py NSAMP SEED MLO MHI
"""
import sys, os, math, random, time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import l3_zv_claude as Z
import largeM3_ms_claude as L


def band(p, M):
    sig = math.sqrt(M / 7.0)
    return sig < p < 7 * sig


def struct_beta(y, M):
    f = Z.fac(y)
    if sum(f.values()) < 2:
        return None
    b = 0
    for p, e in f.items():
        if p <= 7:
            continue
        if not band(p, M):
            return None
        b += e
    return b if b <= 2 else None


def main():
    ns, seed, mlo, mhi = map(int, sys.argv[1:5])
    rng = random.Random(seed)
    spf = list(range(mhi + 1))
    for i in range(2, int(mhi ** 0.5) + 1):
        if spf[i] == i:
            for j in range(i * i, mhi + 1, i):
                if spf[j] == j:
                    spf[j] = i
    t0 = time.process_time()
    mism = 0
    tested = 0
    while tested < ns:
        M = rng.randint(mlo, mhi)
        bM = struct_beta(M, M)
        if bM is None:
            continue
        tested += 1
        fM = Z.fac(M)
        Zp = []
        for y in range(M // 7 + 1, M):
            b = struct_beta(y, M)
            if b is None:
                continue
            if Z.kap_zk(Z.mul([Z.fac(y), fM]), 6, M) > 3:
                Zp.append((y, b))
        # the production code's view
        eM = L.structured(M, M, spf)
        C = [L.structured(y, M, spf) for y in range(M // 7 + 1, M)]
        C = [e for e in C if e is not None]
        Zs = sorted((e.y, e.beta) for e in C if not L.pack2(e, eM, M))
        ok = (Zs == Zp)
        mism += not ok
        seeds = [y for y, b in Zp if b <= 1]
        print('M %d beta %d |Z| %d seeds %d match %s' % (M, bM, len(Zp), len(seeds) if bM == 2 else -1, ok))
        sys.stdout.flush()
    print('# xcheck %d M in [%d, %d] seed %d: mismatches %d cpu %.1f' % (ns, mlo, mhi, seed, mism,
                                                                        time.process_time() - t0))


def dfs_check(Ms):
    """independent re-run of the per-M search for the listed M: candidates from kap_zk, all 6-cliques of
    non-packable pairs through M containing an element of beta <= 1, then NF2', at most one SM-flagged element,
    and the NF0 / NF2 filter of largeM_nfsample_claude.nf_ok.  Prints the number of cliques and of survivors."""
    import largeM_nfsample_claude as NFS
    t0 = time.process_time()
    for M in Ms:
        fM = Z.fac(M)
        bM = struct_beta(M, M)
        cand = []
        for y in range(M // 7 + 1, M):
            b = struct_beta(y, M)
            if b is not None and Z.kap_zk(Z.mul([Z.fac(y), fM]), 6, M) > 3:
                cand.append((y, b))
        F = {y: Z.fac(y) for y, _ in cand}
        F[M] = fM
        sig2 = M / 7.0

        def flag(y):
            return any(9 * y <= a * M and a * a <= sig2 for a in F[y])
        np = {}

        def ok(u, v):
            k = (min(u, v), max(u, v))
            if k not in np:
                np[k] = Z.kap_zk(Z.mul([F[u], F[v]]), 6, M) > 3
            return np[k]
        ys = [y for y, _ in cand]
        beta = dict(cand)
        beta[M] = bM
        cl = 0
        surv = 0

        def rec(ch, rest):
            nonlocal cl, surv
            if len(ch) == 6:
                A = ch + [M]
                if all(beta[y] == 2 for y in A):
                    return
                cl += 1
                if sum(flag(y) for y in A) > 1:
                    return
                from collections import Counter
                c = Counter(p for y in A for p in F[y] if p >= 7)
                if any(v < 3 for v in c.values()):
                    return
                if NFS.nf_ok(A, M, [F[y] for y in A]):
                    surv += 1
                    print('XSURV', M, A)
                return
            for k, y in enumerate(rest):
                rec(ch + [y], [u for u in rest[k + 1:] if ok(y, u)])
        if bM == 2:
            for x in [y for y in ys if beta[y] <= 1]:
                # x = smallest beta <= 1 element of the set
                rest = [u for u in ys if u != x and not (beta[u] <= 1 and u < x) and ok(x, u)]
                rec([x], rest)
        else:
            rec([], ys)
        print('DFS M %d beta %d |Z| %d cliques(with beta<=1) %d survivors %d' % (M, bM, len(ys), cl, surv))
        sys.stdout.flush()
    print('# dfs cpu %.1f' % (time.process_time() - t0))


if __name__ == '__main__':
    if sys.argv[1] == 'dfs':
        dfs_check([int(v) for v in sys.argv[2:]])
    else:
        main()
