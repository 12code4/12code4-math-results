#!/usr/bin/env python3
"""lane2_peel4_check_claude.py -- lane "g(7) part B lane 2" (Claude Opus 5.5 agent), 2026-11-27.

Brute-force check of the peel transitions with |T| >= 4 (the Peeling Lemma in its general form, any T subset of S,
window of length L >= max S; R38 section 2.1) and of the ZI DP extended by quadruple peels, against exact h.
Uses R38's independent checker src/r38_check_claude.py (factor, kappa_div, shared_part, fprod, window_vals,
exact_h, zi_H, rand_set, adversarial_x), unmodified.  Stdlib only.

Rows (for every subset S of A and every T subset of S with |T| = t, on each window):
  P4, P5, P6, P7 : h(S, I) <= h(S \\ T, I) + kappa_L(prod T; h(S \\ T, I))      (t = |T| < |S|)
  PS             : h(S, I) <= kappa_L(prod S; 0)                               (T = S, h(empty) = 0)
  N5 (control)   : the same with kappa evaluated at h(S \\ T) - 1 (caps one step too large): must fail somewhere
  ZI4            : h(A, I) <= H4(A), H4 = ZI DP with base g(1..6), ZK steps, peels |T| in {2, 3, 4}
  ZI4nob         : the same DP with no base bounds
Modes:
  brute SEED NSETS LLO LHI NWIN NLO NHI   random sets (60 % smooth), random and adversarial windows
  exh LMAX NMAX XMAX [LMIN]                every set with max = L, 4 <= |A| <= NMAX, offsets x < XMAX
  sets FILE                                ZI DP with peels (2,3) and (2,3,4) on SET lines of FILE (no windows)
"""
import sys, os, itertools, random
from collections import Counter

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r38_check_claude import (factor, kappa_div, fprod, window_vals, exact_h, zi_H, rand_set,  # noqa: E402
                              adversarial_x)


def check_set(A, L, windows, st):
    n = len(A)
    PA = fprod([factor(a) for a in A])
    primes = sorted(PA)
    caps = [PA[p] for p in primes]
    need = {}
    for mask in range(1 << n):
        f = fprod([factor(A[i]) for i in range(n) if mask >> i & 1])
        need[mask] = tuple(f.get(p, 0) for p in primes)
    H4 = zi_H(A, L, peel=(2, 3, 4))
    H4nob = zi_H(A, L, base=(), peel=(2, 3, 4))
    full = (1 << n) - 1
    for x in windows:
        rows = window_vals(x, L, primes, caps)
        h = {mask: exact_h(need[mask], rows) for mask in range(1 << n)}
        for mask in range(1, 1 << n):
            idxs = [i for i in range(n) if mask >> i & 1]
            m = len(idxs)
            for t in range(4, m + 1):
                for T in itertools.combinations(idxs, t):
                    rest = mask
                    for i in T:
                        rest &= ~(1 << i)
                    G = fprod([factor(A[i]) for i in T])
                    k = kappa_div(G, h[rest], L)
                    row = 'PS' if t == m else 'P%d' % t
                    st[row] += 1
                    if h[mask] > h[rest] + k:
                        st[row + '_viol'] += 1
                        print('VIOLATION', row, A, L, x, [A[i] for i in idxs], [A[i] for i in T], h[mask], h[rest], k)
                    elif h[mask] == h[rest] + k:
                        st[row + '_tight'] += 1
                    if h[rest] >= 1 and h[mask] > h[rest] + kappa_div(G, h[rest] - 1, L):
                        st['N5_viol'] += 1
        st['ZI4'] += 1
        for name, HH in (('ZI4', H4), ('ZI4nob', H4nob)):
            if h[full] > HH:
                st[name + '_viol'] += 1
                print('ZI VIOLATION', name, A, L, x, h[full], HH)
            elif h[full] == HH:
                st[name + '_tight'] += 1


def mode_brute(seed, nsets, llo, lhi, nwin, nlo, nhi):
    rng = random.Random(seed)
    st = Counter()
    for _ in range(nsets):
        L = rng.randint(llo, lhi)
        n = rng.randint(nlo, nhi)
        smooth = rng.random() < 0.6
        Lmax = L if rng.random() < 0.7 else rng.randint(max(n + 1, L // 2), L)
        A = tuple(rand_set(rng, Lmax, n, smooth))
        PA = fprod([factor(a) for a in A])
        size = 1
        for e in PA.values():
            size *= e + 1
        if size > 6000:
            st['skipped'] += 1
            continue
        primes = sorted(PA)
        caps = [PA[p] for p in primes]
        wins = [rng.randrange(0, 10 ** 12) if w % 2 == 0 else adversarial_x(rng, primes, caps, L) for w in range(nwin)]
        check_set(A, L, wins, st)
        st['sets'] += 1
    print('BRUTE4 seed %d nsets %d L %d-%d nwin %d n %d-%d :' % (seed, nsets, llo, lhi, nwin, nlo, nhi),
          ' '.join('%s=%d' % kv for kv in sorted(st.items())), flush=True)


def mode_exh(lmax, nmax, xmax, lmin):
    st = Counter()
    for L in range(lmin, lmax + 1):
        for n in range(4, nmax + 1):
            for rest in itertools.combinations(range(2, L), n - 1):
                A = tuple(sorted(rest + (L,)))
                PA = fprod([factor(a) for a in A])
                period = 1
                for p, e in PA.items():
                    period *= p ** e
                check_set(A, L, list(range(min(xmax, period))), st)
                st['sets'] += 1
    print('EXH4 L %d-%d nmax %d xmax %d :' % (lmin, lmax, nmax, xmax),
          ' '.join('%s=%d' % kv for kv in sorted(st.items())), flush=True)


def mode_sets(fname):
    c = Counter()
    for line in open(fname):
        w = line.split()
        if not w or w[0] != 'SET':
            continue
        A = tuple(int(t) for t in w[1:8])
        h3 = zi_H(A, max(A), peel=(2, 3))
        h4 = zi_H(A, max(A), peel=(2, 3, 4))
        c[(h3, h4)] += 1
        print('SETH', ' '.join(map(str, A)), 'H3', h3, 'H4', h4, flush=True)
    print('SETS4 %s (H3, H4) histogram:' % fname, dict(c))


if __name__ == '__main__':
    m = sys.argv[1]
    a = [int(t) for t in sys.argv[2:]] if m != 'sets' else sys.argv[2:]
    if m == 'brute':
        mode_brute(*a)
    elif m == 'exh':
        mode_exh(a[0], a[1], a[2], a[3] if len(a) > 3 else a[0])
    elif m == 'sets':
        mode_sets(a[0])
