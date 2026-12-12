#!/usr/bin/env python3
"""largeM2_msdp_claude.py -- g(7), large-M lane 2 (Claude Opus 5.5 agent, 2026-11-28).  stdlib only.

Lemma MS (Entry 193) test bench: a *pattern* version of the ZV DP that is uniform in M, run on NF-filtered sets
outside Gamma_2.  Notes: notes/g7-largeM2-2026-11-claude.md, section 4.

Pattern.  Fix sigma = sqrt(M/7) and an integer sigma1 <= sigma.  Primes of A are classed as small (2, 3, 5: kept
exactly), medium (7 <= q <= sigma: label, only q >= 7 is used) and band (sigma < p < 7 sigma: label, only p >= sigma1+1
is used).  The pattern of A is its exponent matrix over these labels.  Floor lower bounds (Lemma PF of the note):

  (G) generic:  d = c * (r medium units) * (b band units), c 5-smooth:  d <= c sigma^r (7 sigma)^b, so
                floor(M/d) >= floor(7^(1-b) sigma1^(2-r-b) / c)        (0 if r + b >= 3)
  (X) divisor:  d | x for some x in A:  floor(M/d) >= x/d >= LB(x/d),  LB = (small part) * 7^(#medium units) *
                (sigma1+1)^(#band units)                                   (x <= M)

F(d) = min(BIG, max(G, X)).  Both are lower bounds for every M >= 7 sigma1^2 and every set with this pattern, so by
the argument of Lemma TY (any lower bounds F <= floor(M/q) keep the ZV DP an upper bound) H_pat(pattern; sigma1)
bounds h(A, I) for all such A and all windows.  The DP itself is largeM_types_claude.dp with floorM replaced.

usage:
  bench MODE MLO MHI MAXSETS TLIM SEED SIGMA1   NF sample as in largeM_nfsample_claude (pool modes fano, smooth,
                                                mixed, medband, or a comma list of primes), each survivor not in
                                                Gamma_2 gets H_real (l3_zv_claude.dp) and H_pat
"""
import sys, os, math, time, random
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import largeM_types_claude as T
import largeM_nfsample_claude as NFS
import l3_zv_claude as Z

BIG = T.BIG
PAT = {'elems': None, 's1': 35, 'medlb': 7, 'cls': None}


def classify(A, M):
    sig = math.sqrt(M / 7)
    primes = sorted({p for a in A for p in Z.fac(a)})
    lab = {}
    nb = nm = 0
    cls = {}
    for p in primes:
        if p <= 5:
            lab[p] = p
            cls[p] = 's'
        elif p <= sig:
            nm += 1
            lab[p] = -100 - nm
            cls[lab[p]] = 'm'
        elif p < 7 * sig:
            nb += 1
            lab[p] = -nb
            cls[lab[p]] = 'b'
        else:
            raise ValueError('prime >= 7 sigma (NF5 violated): %d' % p)
    fa = []
    for a in A:
        fa.append({lab[p]: e for p, e in Z.fac(a).items()})
    return fa, cls


def lb_of(f):
    s1 = PAT['s1']
    v = 1
    for p, e in f.items():
        if e <= 0:
            continue
        c = PAT['cls'][p]
        if c == 's':
            v *= p ** e
        elif c == 'm':
            v *= PAT['medlb'] ** e
        else:
            v *= (s1 + 1) ** e
        if v >= BIG:
            return BIG
    return v


def floor_pat(primes, ex):
    s1 = PAT['s1']
    cls = PAT['cls']
    c = 1
    r = b = 0
    for p, e in zip(primes, ex):
        if e == 0:
            continue
        k = cls[p]
        if k == 's':
            c *= p ** e
        elif k == 'm':
            r += e
        else:
            b += e
    # (G)
    if r + b >= 3:
        g = 0
    else:
        num = 7 ** (1 - b) * s1 ** (2 - r - b) if b <= 1 else s1 ** (2 - r - b)
        den = c * (7 if b == 2 else 1)
        g = num // den
    best = min(BIG, g)
    # (X)
    d = {p: e for p, e in zip(primes, ex) if e}
    for f in PAT['elems']:
        if all(f.get(p, 0) >= e for p, e in d.items()):
            cof = {p: f[p] - d.get(p, 0) for p in f}
            v = lb_of(cof)
            if v > best:
                best = v
                if best >= BIG:
                    return BIG
    return best


T.floorM = floor_pat          # kv in largeM_types_claude looks floorM up at call time


def hpat(A, M, sigma1, medlb=7):
    fa, cls = classify(A, M)
    PAT['elems'] = fa
    PAT['cls'] = cls
    PAT['s1'] = sigma1
    PAT['medlb'] = medlb
    T.kv.cache_clear()
    full = (1 << len(A)) - 1
    best = T.INF
    for st, peels in enumerate(((), (2,), (2, 3), (2, 3, 4))):
        best = min(best, T.dp(fa, peels)[full])
        if best <= 9:
            return best, st
    return best, 9


def bench(mode, mlo, mhi, maxsets, tlim, seed, sigma1):
    st = Counter()
    rng = random.Random(seed)
    t0 = time.time()
    out = []

    # wrap NFS.staged so that every NF survivor outside Gamma_2 is also scored by the pattern DP
    orig = NFS.staged

    def both(A, M):
        Hr, sr = orig(A, M)
        if math.sqrt(M / 7) < sigma1:
            st['skip_small_M'] += 1
            return Hr, sr
        Hp, sp = hpat(A, M, sigma1)
        Hp7, _ = (Hp, sp)
        st['pat_H%d' % Hp] += 1
        st['pat_stage%d' % sp] += 1
        if Hp >= 10:
            st['pat_open'] += 1
            print('PATOPEN', M, A, 'Hreal', Hr)
            sys.stdout.flush()
        return Hr, sr
    NFS.staged = both
    if mode[0].isdigit():
        pool = [2, 3, 5] + [int(x) for x in mode.split(',')]
        Ms = [x for x in NFS.smooth_upto(pool, mhi) if x >= mlo]
        rng.shuffle(Ms)
        NFS.run(pool, Ms, maxsets, tlim, st, mode)
    else:
        # same pool generators as largeM_nfsample_claude.main
        while time.time() - t0 < tlim and st['sets'] < maxsets:
            Mt = rng.randint(mlo, mhi)
            sig = math.sqrt(Mt / 7)
            isp = NFS.isprime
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
    print('# bench %s M in [%d, %d] seed %d sigma1 %d: %s (%.1f s, cpu %.1f s)' % (
        mode, mlo, mhi, seed, sigma1, dict(sorted(st.items())), time.time() - t0, time.process_time()))


if __name__ == '__main__':
    if sys.argv[1] == 'bench':
        bench(sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), float(sys.argv[6]),
              int(sys.argv[7]), int(sys.argv[8]))
