#!/usr/bin/env python3
"""largeM_nfsample_claude.py -- g(7) large-M lane (Claude Opus 5.5 agent, 2026-11-27).  stdlib only.

Numerical test of the missing lemma of notes/g7-largeM-2026-11-claude.md (outside the class Gamma_2).
For a prime pool P (always containing 2, 3, 5) and a scale, enumerate 7-sets A of P-smooth composites with max A = M
that pass the window-free necessary conditions NF of the note (each a consequence of refereed lemmas):

  NF1  every element composite and > M/7                                    (Cascade)
  NF3  m(x) m(y) > M/7 for x != y, m(x) = x / P(x)                          (pair peel at (6, 3))
  NF0  r_A(b) composite and > M/9 for every b                               (Lemma ZR on A)
  NF2  r_{A \\ a}(b) composite and > M/7 for all a != b                     (Lemma ZR on A \\ a)

and that are NOT in Gamma_2 (some element has fewer than two prime factors in (sigma, 7 sigma), sigma = sqrt(M/7)).
Each survivor gets the ZV DP of Theorem ZV (l3_zv_claude.dp, refereed in Entry 187), peels staged 0, 2, 2-3, 2-4.
Reports H histogram; any H = 10 set is printed (a set the present lemmas do not close; NOT a claim that h = 10).

usage: largeM_nfsample_claude.py POOLSPEC MLO MHI MAXSETS TIMELIMIT
  POOLSPEC: comma list of primes >= 7 (2, 3, 5 always added), or 'fano', 'smooth', 'mixed', 'medband' with SEED
"""
import sys, time, math, itertools, random
from collections import Counter
sys.path.insert(0, __file__.rsplit('/', 1)[0])
import l3_zv_claude as Z
PER_M = 25          # at most this many NF survivors per M (spread the sample over many M)
LEAF_CAP = 200000   # at most this many 7-set leaves per M


def isprime(n):
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = 3
    while d * d <= n:
        if n % d == 0:
            return False
        d += 2
    return True


def smooth_upto(pool, hi):
    out = [1]
    for p in pool:
        new = []
        for x in out:
            y = x
            while y <= hi:
                new.append(y)
                y *= p
        out = new
    return sorted(out)


def fac(n):
    return Z.fac(n)


def shared(b, others_f, fb):
    r = 1
    for p, e in fb.items():
        if any(p in f for f in others_f):
            r *= p ** e
    return r


def nf_ok(A, M, F):
    n = len(A)
    for i in range(n):
        oth = [F[j] for j in range(n) if j != i]
        r = shared(A[i], oth, F[i])
        if r == 1 or isprime(r) or r * 9 <= M:
            return False
    for a in range(n):
        for i in range(n):
            if i == a:
                continue
            oth = [F[j] for j in range(n) if j not in (a, i)]
            r = shared(A[i], oth, F[i])
            if r == 1 or isprime(r) or r * 7 <= M:
                return False
    return True


def beta(x, F, sig):
    return sum(e for p, e in F.items() if sig < p < 7 * sig)


def staged(A, M):
    full = (1 << len(A)) - 1
    best = 99
    for peels in ((), (2,), (2, 3), (2, 3, 4)):
        best = min(best, Z.dp(A, M, peels, 'zv')[full])
        if best <= 9:
            return best, len(peels)
    return best, 9


def run(pool, Ms, maxsets, tlim, st, label):
    t0 = time.time()
    for M in Ms:
        if time.time() - t0 > tlim or st['sets'] >= maxsets:
            break
        sig = math.sqrt(M / 7)
        cands = [x for x in smooth_upto(pool, M) if M / 7 < x < M and not isprime(x)]
        F = {x: fac(x) for x in cands + [M]}
        m = {x: x // max(F[x]) for x in F}
        # NF3 compatibility with M
        cands = [x for x in cands if m[x] * m[M] * 7 > M]
        if len(cands) < 6:
            continue
        adj = {x: set(y for y in cands if y != x and m[x] * m[y] * 7 > M) for x in cands}
        cands.sort()
        st['M_tried'] += 1
        s_at_M = st['sets']
        l_at_M = st['leaves']

        def rec(chosen, start):
            if time.time() - t0 > tlim or st['sets'] >= maxsets or st['sets'] - s_at_M >= PER_M or \
                    st['leaves'] - l_at_M >= LEAF_CAP:
                return
            if len(chosen) == 6:
                A = tuple(sorted(chosen + [M]))
                st['leaves'] += 1
                FA = [F[x] for x in A]
                if not nf_ok(A, M, FA):
                    return
                if all(beta(x, F[x], sig) == 2 for x in A):
                    st['gamma2'] += 1
                    return
                st['sets'] += 1
                H, stg = staged(A, M)
                st['H%d' % H] += 1
                st['stage%d' % stg] += 1
                if H >= 10:
                    print('H10', label, M, A, 'betas', [beta(x, F[x], sig) for x in A])
                    sys.stdout.flush()
                return
            for k in range(start, len(cands)):
                x = cands[k]
                if all(x in adj[y] for y in chosen):
                    rec(chosen + [x], k + 1)
        rec([], 0)
    return st


def main():
    spec = sys.argv[1]
    mlo, mhi = int(sys.argv[2]), int(sys.argv[3])
    maxsets, tlim = int(sys.argv[4]), float(sys.argv[5])
    seed = int(sys.argv[6]) if len(sys.argv) > 6 else 1
    rng = random.Random(seed)
    st = Counter()
    t0 = time.time()
    if spec[0].isdigit():
        pool = [2, 3, 5] + [int(x) for x in spec.split(',')]
        Ms = [x for x in smooth_upto(pool, mhi) if x >= mlo]
        rng.shuffle(Ms)
        run(pool, Ms, maxsets, tlim, st, spec)
    else:
        while time.time() - t0 < tlim and st['sets'] < maxsets:
            Mt = rng.randint(mlo, mhi)
            sig = math.sqrt(Mt / 7)
            if spec == 'fano':        # medium primes near M^(1/3)
                c = [p for p in range(7, int(1.6 * Mt ** (1 / 3)) + 1) if isprime(p) and p > 0.5 * Mt ** (1 / 3)]
                ex = rng.sample(c, min(len(c), rng.randint(4, 6)))
            elif spec == 'smooth':    # 5-smooth plus at most one or two medium primes
                c = [p for p in range(7, int(sig) + 1) if isprime(p)]
                ex = rng.sample(c, min(len(c), rng.randint(0, 2)))
            elif spec == 'mixed':     # band primes plus 5-smooth cofactors (beta = 1 elements s * p)
                c = [p for p in range(int(sig) + 1, int(7 * sig)) if isprime(p)]
                ex = rng.sample(c, min(len(c), rng.randint(1, 3)))
            else:                     # 'medband': medium primes in (sigma/7, sigma) with band primes
                c1 = [p for p in range(max(7, int(sig / 7)), int(sig) + 1) if isprime(p)]
                c2 = [p for p in range(int(sig) + 1, int(7 * sig)) if isprime(p)]
                ex = rng.sample(c1, min(len(c1), rng.randint(1, 2))) + rng.sample(c2, min(len(c2), rng.randint(1, 3)))
            pool = [2, 3, 5] + sorted(ex)
            Ms = [x for x in smooth_upto(pool, int(Mt * 1.3)) if Mt * 0.77 <= x and not isprime(x)]
            rng.shuffle(Ms)
            run(pool, Ms[:3], maxsets, max(1.0, tlim - (time.time() - t0)), st, spec + ':' + ','.join(map(str, ex)))
    print('# %s M in [%d, %d] seed %d: %s  (%.1f s)' % (spec, mlo, mhi, seed, dict(sorted(st.items())),
                                                       time.time() - t0))


if __name__ == '__main__':
    main()
