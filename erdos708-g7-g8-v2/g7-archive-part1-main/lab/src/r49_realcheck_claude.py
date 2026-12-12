#!/usr/bin/env python3
"""r49_realcheck_claude.py -- referee R49 of the sigma1 = 8 extension in Entry 198 (Claude Opus 5.5 agent,
2026-11-28).  stdlib only.

Lemma TY at sigma1 = 8 on real sets: random real Gamma_2 sets with 448 <= max A = M <= 4731 (2-4 band primes in
(sigma, 7 sigma), sigma = sqrt(M/7) of the actual max, cofactors 1..6, 7 distinct elements, every band prime in >= 3
elements; half the M below 1200, half the primes near sqrt(M)).  For each set:
  H_real  = src/l3_zv_claude.dp(A, M, peels, 'zv')  (exact floors, refereed Entry 187)
  H_exact = the LANE's type DP (largeM_types_claude.dp, fast kv, no memo) with the exact k_ij = floor(M/p_i p_j) and
            sigma1 = floor(sigma)
  H_root  = the same DP with the root floor vector (k = max cofactor on the slot, 0 elsewhere) and sigma1 = 8,
            i.e. the value the sigma1 = 8 run certifies
for peels = () and (2,).  Lemma TY predicts H_real <= H_exact <= H_root.

usage: r49_realcheck_claude.py N SEED CAP OUTDIR   (env R49_NOPAIR=1: peels = () only)
"""
import sys, os, math, random, time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import l3_zv_claude as Z
import largeM_types_claude as T
import largeM2_fast_claude          # the lane's fast kv
import r49_sigma8_claude as D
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


def gen_one(rng):
    lowM = rng.random() < 0.5
    Mt = rng.randint(448, 1200) if lowM else rng.randint(1200, 4731)
    sig = math.sqrt(Mt / 7)
    k = rng.choice((2, 3, 3, 4, 4, 4))
    lo, hi = int(sig) + 1, int(7 * sig)
    if rng.random() < 0.5:
        lo, hi = max(lo, int(0.55 * math.sqrt(Mt))), min(hi, int(1.8 * math.sqrt(Mt)))
    cand = [p for p in range(lo, hi + 1) if isprime(p)]
    if len(cand) < k:
        return None
    P = sorted(rng.sample(cand, k))
    allel = [((i, j), s, s * P[i] * P[j]) for i in range(k) for j in range(i, k) for s in range(1, 7)
             if s * P[i] * P[j] <= Mt]
    if len(allel) < 7:
        return None
    E = rng.sample(allel, 7)
    vals = [v for _, _, v in E]
    if len(set(vals)) < 7:
        return None
    M = max(vals)
    if not 448 <= M <= 4731:
        return None
    s2 = math.sqrt(M / 7)
    if not all(s2 < p < 7 * s2 for p in P):
        return None
    if not all(sum(1 for (i, j), _, _ in E if v in (i, j)) >= 3 for v in range(k)):
        return None
    return M, k, P, E


def type_value(k, E, kvec, sigma1, peels):
    fa = [T.elem(sl, s) for sl, s, _ in E]
    T.set_oracle(kvec, sigma1)
    return T.dp(fa, peels)[127]


def main():
    n, seed, cap, outdir = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]), sys.argv[4]
    rng = random.Random(seed)
    led = D.Ledger(outdir, 'realcheck_%d' % seed)
    st = Counter()
    out = os.path.join(outdir, 'realcheck_seed%d.txt' % seed)
    Ms = []
    with open(out, 'w') as fh:
        fh.write('# M k A | peels: H_real H_exact H_root ...\n')
        got = tries = 0
        while got < n and tries < 10 ** 6:
            tries += 1
            g = gen_one(rng)
            if g is None:
                continue
            M, k, P, E = g
            if got % 20 == 0 and led.over(cap):
                fh.write('# STOP cap\n')
                break
            A = tuple(sorted(v for _, _, v in E))
            sl_all = T.slots(k)
            exact = {T.bandkey(sl): min(6, M // (P[sl[0]] * P[sl[1]])) for sl in sl_all}
            root = {T.bandkey(sl): 0 for sl in sl_all}
            for sl, s, _ in E:
                root[T.bandkey(sl)] = max(root[T.bandkey(sl)], s)
            assert all(exact[x] >= root[x] for x in root)
            row = []
            for peels in (((),) if os.environ.get('R49_NOPAIR') else ((), (2,))):
                hr = Z.dp(A, M, peels, 'zv')[127]
                he = type_value(k, E, exact, int(math.isqrt(M // 7)), peels)
                ht = type_value(k, E, root, 8, peels)
                row.append((hr, he, ht))
                tag = 'p%d' % len(peels)
                st[tag + '_n'] += 1
                if hr > he:
                    st[tag + '_VIOL_real>exact'] += 1
                if he > ht:
                    st[tag + '_VIOL_exact>root'] += 1
                if hr == ht:
                    st[tag + '_real=root'] += 1
                if ht >= 10:
                    st[tag + '_root>=10'] += 1
            got += 1
            Ms.append(M)
            st['M<1200'] += M < 1200
            fh.write('%d %d %s | %s\n' % (M, k, ','.join(map(str, A)), ' '.join('%d %d %d' % r for r in row)))
            fh.flush()
        led.write()
        msg = '# realcheck seed %d: %d sets, M in [%d, %d], %s' % (seed, got, min(Ms), max(Ms), dict(sorted(st.items())))
        fh.write(msg + '\n')
    print(msg)


if __name__ == '__main__':
    main()
