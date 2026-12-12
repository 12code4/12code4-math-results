#!/usr/bin/env python3
"""r47_realcheck_claude.py -- referee R47 of Entry 196 (Claude Opus 5.5 agent, 2026-11-28).  stdlib only.

Sanity check of Theorem G2' in its NEW range 4732 <= M < 8575 (sigma1 = 26): random real Gamma_2 sets (2-4 band
primes in (sigma, 7 sigma), cofactors 1..6, every band prime in >= 3 elements, 7 distinct elements, max A = M),
their real Theorem-ZV value without peels (src/l3_zv_claude.dp, exact floors, refereed in Entry 187), and their
type in r47_typedp_claude's compact format.  Lemma TY predicts H_real <= H_type(root, sigma1 = 26); the C program
computes H_type and `cmp` checks the inequality.

  gen N SEED MLO MHI OUT      write N sets: lines "idx k i j s ... | M A H_real0"
  cmp GENFILE MYOUT           check H_real0 <= H0_type for every set
"""
import sys, os, math, random
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from collections import Counter


def isprime(n):
    if n < 2:
        return False
    d = 2
    while d * d <= n:
        if n % d == 0:
            return False
        d += 1
    return True


def gen(n, seed, mlo, mhi, out):
    import l3_zv_claude as Z
    rng = random.Random(seed)
    got = 0
    tries = 0
    with open(out, 'w') as fh:
        while got < n and tries < 10 ** 6:
            tries += 1
            Mt = rng.randint(mlo, mhi)
            sig = math.sqrt(Mt / 7)
            k = rng.choice((2, 3, 3, 4, 4, 4))
            lo, hi = int(sig) + 1, int(7 * sig)
            if rng.random() < 0.5:     # concentrate near sqrt(M), where the cofactor floors are tight
                lo, hi = max(lo, int(0.55 * math.sqrt(Mt))), min(hi, int(1.8 * math.sqrt(Mt)))
            cand = [p for p in range(lo, hi + 1) if isprime(p)]
            if len(cand) < k:
                continue
            P = sorted(rng.sample(cand, k))
            allel = [((i, j), s, s * P[i] * P[j]) for i in range(k) for j in range(i, k) for s in range(1, 7)
                     if s * P[i] * P[j] <= Mt]
            if len(allel) < 7:
                continue
            E = rng.sample(allel, 7)
            vals = [v for _, _, v in E]
            if len(set(vals)) < 7:
                continue
            M = max(vals)
            if M < mlo:
                continue
            s2 = math.sqrt(M / 7)
            if not all(s2 < p < 7 * s2 for p in P):
                continue
            if not all(sum(1 for (i, j), _, _ in E if v in (i, j)) >= 3 for v in range(k)):
                continue
            A = tuple(sorted(vals))
            H0 = Z.dp(A, M, (), 'zv')[127]
            fh.write('%d %d %s | %d %s %d\n' % (got, k, ' '.join('%d %d %d' % (i, j, s) for (i, j), s, _ in E), M,
                                               ','.join(map(str, A)), H0))
            got += 1
    print('# gen %d sets in %d tries, M in [%d, %d]' % (got, tries, mlo, mhi))


def cmp(genf, myout):
    real = {}
    Ms = []
    with open(genf) as fh:
        for line in fh:
            a, b = line.split('|')
            idx = int(a.split()[0])
            M, A, H0 = b.split()
            real[idx] = int(H0)
            Ms.append(int(M))
    st = Counter()
    with open(myout) as fh:
        for line in fh:
            if line.startswith('#'):
                continue
            idx, code, h0, stg = line.split()
            hr, ht = real[int(idx)], int(h0)
            st['n'] += 1
            st['real_H%d' % hr] += 1
            st['type_H%d' % ht] += 1
            if hr > ht:
                st['VIOLATION'] += 1
                print('VIOLATION', idx, hr, ht)
            elif hr == ht:
                st['equal'] += 1
    print('# realcheck: M in [%d, %d], %s' % (min(Ms), max(Ms), dict(sorted(st.items()))))


if __name__ == '__main__':
    if sys.argv[1] == 'gen':
        gen(int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), sys.argv[6])
    else:
        cmp(sys.argv[2], sys.argv[3])
