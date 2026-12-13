#!/usr/bin/env python3
"""Own recomputation of the integer certificate (A.2), inequality (6) of Part III of the paper, of Paliy's note of 2026-12-12
("An integral bound for Erdos Problem 708", Appendix A), written from the mathematical
statement only (no third-party code was read or run).

For each N in [9, NMAX]:
    b0 = pi(floor(N/3)) + 2            (number of primes p <= z in the cutoff)
    R  = N - b0
    T  = sum over the first b0 primes p and j >= 1 of floor((N-1)/p^j)
    H  = pi(N) - b0 + (1/2) * max(pi(floor(N/2)) - b0, 0)
    claim (A.2):  max_{k=1..5} ((k+2) R - T) / 2^(k+1)  >=  H.

All arithmetic is exact (integers, everything scaled by 64).  T is computed two ways
for cross-checking when --slow is given: directly from the definition (slow, small
range) and via  T = S(N-1) - #{excluded primes p <= N-1} - #{excluded primes p with 2p <= N-1},
S(x) = sum_{m <= x} Omega(m), valid because every excluded prime exceeds N/3.

Usage: python3 scalar_a2.py [NMAX=2000000] [--slow CHECKMAX]
"""
import sys, time
import numpy as np

def main():
    args = [a for a in sys.argv[1:] if not a.startswith('--')]
    NMAX = int(args[0]) if args else 2_000_000
    slow = None
    if '--slow' in sys.argv:
        slow = int(sys.argv[sys.argv.index('--slow') + 1])
        args = [a for a in args if a != str(slow)] or args
    t0 = time.time()
    # Omega(m) for m <= NMAX by a sieve over prime powers
    omega = np.zeros(NMAX + 1, dtype=np.int64)
    isp = np.ones(NMAX + 1, dtype=bool); isp[:2] = False
    for p in range(2, int(NMAX ** 0.5) + 1):
        if isp[p]:
            isp[p * p::p] = False
    primes = np.nonzero(isp)[0]
    for p in primes.tolist():
        q = p
        while q <= NMAX:
            omega[q::q] += 1
            q *= p
    S = np.cumsum(omega)                    # S[x] = sum_{m<=x} Omega(m)
    pi = np.cumsum(isp.astype(np.int64))    # pi[x]
    plist = primes.tolist()

    min_margin = None; arg = None; checked = 0; vacuous = 0; fails = []
    for N in range(9, NMAX + 1):
        b0 = int(pi[N // 3]) + 2
        piN = int(pi[N])
        if b0 > piN:
            vacuous += 1
        R = N - b0
        exc1 = max(int(pi[N - 1]) - b0, 0)
        exc2 = max(int(pi[(N - 1) // 2]) - b0, 0)
        T = int(S[N - 1]) - exc1 - exc2
        if slow is not None and N <= slow:
            Td = 0
            for p in plist[:b0]:
                q = p
                while q <= N - 1:
                    Td += (N - 1) // q
                    q *= p
            assert Td == T, (N, Td, T)
            # every excluded prime must exceed N/3
            if b0 < len(plist) and plist[b0] <= N:
                assert 3 * plist[b0] > N, (N, plist[b0])
        H64 = 64 * (piN - b0) + 32 * max(int(pi[N // 2]) - b0, 0)
        best64 = max(((k + 2) * R - T) * (64 >> (k + 1)) for k in range(1, 6))
        margin = best64 - H64
        checked += 1
        if margin < 0:
            fails.append(N)
        if min_margin is None or margin < min_margin:
            min_margin, arg = margin, N
    print(f"N from 9 through {NMAX}: checked {checked}, vacuous (b0 > pi(N)) {vacuous}, failures {len(fails)}")
    print(f"minimum of 64*margin = {min_margin}, first attained at N = {arg}")
    if fails:
        print("FAILURES at N =", fails[:20])
    if slow is not None:
        print(f"T cross-checked against the direct definition for N <= {slow}")
    print(f"runtime {time.time() - t0:.1f} s")
    return 0 if not fails else 1

if __name__ == '__main__':
    sys.exit(main())
