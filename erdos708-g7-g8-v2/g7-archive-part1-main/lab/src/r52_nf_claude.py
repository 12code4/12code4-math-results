#!/usr/bin/env python3
"""r52_nf_claude.py -- R52: independent checks of Lemma NF (Entry 193, M >= 441) and Lemma NF-G (Entry 202,
125 <= M <= 440).  Referee's own code; R40's exact checker all_h (numpy, lab code independent of NF/ZV) is used only
in mode 'cert' for exact h at real size.

modes
  gs ALLOT MMAX           GS(M; 7) for 125 <= M <= MMAX by a closed form written from the definition (no lab code):
                          d is W'-packable at (7, 2) for window length L iff d = 1 or prime, or d composite with
                          L >= 8d (one piece), or d = p*c (p prime, c composite) with L >= 8c, or d = pq (two primes),
                          or d = u*v (u >= v composite) with L >= max(8u, 9v).  minL(d) = least such L; GS(M; 7) =
                          {d <= M : minL(d) > M}.
  logic ALLOT SEED N      (i) ST-low count; (ii) the NF-G case analysis of NF2': random 7-sets with max M in
                          [125, 440] in which some prime p >= 7 has <= 2 carriers (forced, incl. a carrier in G(M));
                          each must violate NF2-G or NF0 (else the proof's case split has a hole); (iii) same for
                          M in [441, 2000] against NF2 for all a.
  cert ALLOT SEED N MLO MHI   exact h (R40 all_h) of every subset on random and adversarial windows, few-prime
                          7-sets of composites in (M/7, M], and the inequalities NF's proof chains together:
                          C1 Peeling T = {a}: h(A) <= h(A-a) + kappa_W'(a; h(A-a))
                          C2 ZR on S = A-a, b: r_{A-a}(b) in {1, prime} or floor(M/r) >= h(A-a-b)+1
                             => h(A-a) <= h(A-a-b)+1
                          C3 chain NF2: a not in G(M), h(A-a) <= 7 => h(A) <= 9 (needs kappa_W'(a;7) <= 2)
                          C4 pair: m(x)m(y) <= M/7 => h(A) <= h(A-x-y)+3
                          C5 NF0 / ZR at A: r_A(b) in {1, prime} or r <= M/9 => h(A) <= h(A-b)+1 when h(A-b) <= 8
                          C6 Theorem ZV DP (no base bounds, peels 2..4) >= exact h(A)
"""
import sys, os, random, itertools
from collections import Counter
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import r52_lib_claude as R
import r52_ledger_claude as LG


def isprime(n):
    return n >= 2 and all(n % d for d in range(2, int(n ** 0.5) + 1))


def omega_big(n):
    return sum(R.factor(n).values())


def minL_table(N):
    INF = 10 ** 18
    mL = [INF] * (N + 1)
    for d in range(1, N + 1):
        if d == 1 or isprime(d):
            mL[d] = 0
            continue
        best = 8 * d                                  # one composite piece
        for u in range(2, int(d ** 0.5) + 1):
            if d % u:
                continue
            v = d // u                                 # u <= v
            pu, pv = isprime(u), isprime(v)
            if pu and pv:
                best = 0
            elif pu:
                best = min(best, 8 * v)
            elif pv:
                best = min(best, 8 * u)
            else:
                best = min(best, max(8 * v, 9 * u))   # larger piece v gets cap L/8, smaller u gets L/9
        mL[d] = best
    return mL


def gs_table(MMAX):
    mL = minL_table(MMAX)
    out = {}
    for M in range(125, MMAX + 1):
        out[M] = [d for d in range(2, M + 1) if mL[d] > M]
    return out


def mode_gs(MMAX):
    T = gs_table(MMAX)
    claim = {125: (125, 199), 147: (147, 167), 175: (175, 199), 245: (245, 279), 343: (343, 391)}
    bad = 0
    for M in range(125, MMAX + 1):
        exp = [d for d, (lo, hi) in claim.items() if lo <= M <= hi]
        if sorted(T[M]) != sorted(exp):
            bad += 1
            if bad <= 20:
                print('GS MISMATCH M', M, 'computed', T[M], 'claimed', exp)
    nonempty_ge441 = [M for M in range(441, MMAX + 1) if T[M]]
    print('GS: M in [125, %d], mismatches with the Entry 202 table (and with GS = {} above 440): %d' % (MMAX, bad))
    print('GS: M >= 441 with GS(M;7) nonempty:', nonempty_ge441[:10], 'count', len(nonempty_ge441))
    # spot-check the closed form against the referee's general W' decider r52_lib.wp_kappa on a sample
    rng = random.Random(3)
    mis = 0
    for _ in range(3000):
        M = rng.randint(125, MMAX)
        d = rng.randint(2, M)
        a = R.wp_kappa(R.factor(d), 7, M) > 2
        if a != (d in T[M]):
            mis += 1
            print('DECIDER MISMATCH', M, d)
    for M in (125, 147, 150, 175, 199, 245, 279, 343, 391, 392, 440, 441):
        dec = [d for d in range(2, M + 1) if R.wp_kappa(R.factor(d), 7, M) > 2]
        if dec != T[M]:
            mis += 1
            print('DECIDER MISMATCH (full M)', M, dec, T[M])
    print('GS: closed form vs r52_lib.wp_kappa: 3000 random (M, d) + 12 full M, mismatches', mis)
    return T


def shared(F, i, excl):
    r = 1
    for p, e in F[i].items():
        if any(p in F[j] for j in range(len(F)) if j != i and j != excl):
            r *= p ** e
    return r


def nf2_fails(A, M, gset):
    """True iff some a not in G, b != a has r_{A-a}(b) in {1, prime} or <= M/7 (i.e. NF2-G is violated)"""
    F = [R.factor(a) for a in A]
    for a in range(len(A)):
        if A[a] in gset:
            continue
        for b in range(len(A)):
            if b == a:
                continue
            r = shared(F, b, a)
            if r == 1 or isprime(r) or 7 * r <= M:
                return True
    return False


def nf0_fails(A, M):
    F = [R.factor(a) for a in A]
    for b in range(len(A)):
        r = shared(F, b, -1)
        if r == 1 or isprime(r) or 9 * r <= M:
            return True
    return False


def mode_logic(seed, N):
    T = gs_table(440)
    # (i) ST-low count
    nonst = []
    for M in range(125, 441):
        f = R.factor(M)
        if len(f) == 1 and f.get(M) == 1:
            nonst.append(M)
            continue
        if any(p >= 11 and p * p >= 7 * M for p in f):
            nonst.append(M)
    nprime = sum(1 for M in nonst if isprime(M))
    print('ST-low: M in [125, 440] not of ST-low form: %d (%d primes, %d with a prime p >= 11, p^2 >= 7M)' % (
        len(nonst), nprime, len(nonst) - nprime))
    # (ii) NF2' case analysis below 441, (iii) above 441 (G empty)
    rng = random.Random(seed)
    st = Counter()
    for k in range(N):
        if LG.budget_left() <= 0:
            st['stopped'] = 1
            break
        M = rng.randint(125, 440) if k % 2 == 0 else rng.randint(441, 2000)
        g = set(T[M]) if M <= 440 else set()
        p = rng.choice([7, 7, 7, 11, 13, 17, 19, 23])
        ncar = rng.choice([1, 2])
        cands_p = [y for y in range(2, M) if y % p == 0]
        cands_np = [y for y in range(2, M) if y % p]
        if M % p == 0:
            ncar_rest = ncar - 1
        else:
            ncar_rest = ncar
        gp = [d for d in g if d % p == 0 and d != M]
        chosen = []
        if ncar_rest > 0 and gp and rng.random() < 0.7:
            chosen.append(rng.choice(gp))
        while len([y for y in chosen if y % p == 0]) < ncar_rest:
            y = rng.choice(cands_p)
            if y not in chosen:
                chosen.append(y)
        # fill with non-multiples of p, biased to composites sharing primes
        while len(chosen) < 6:
            y = rng.choice(cands_np)
            if y not in chosen:
                chosen.append(y)
        A = tuple(sorted(chosen + [M]))
        if sum(1 for y in A if y % p == 0) > 2 or len(set(A)) != 7:
            continue
        st['sets'] += 1
        if any(y in g for y in A if y % p == 0):
            st['sets_with_G_carrier'] += 1
        if nf2_fails(A, M, g):
            st['ok_violates_NF2G'] += 1
        elif nf0_fails(A, M):
            st['HOLE_only_NF0'] += 1
            print('HOLE_only_NF0', M, A, p)
        else:
            st['HOLE'] += 1
            print('HOLE', M, A, p)
    for key in sorted(st):
        print('LOGIC %s %d' % (key, st[key]))


def mode_cert(seed, N, mlo, mhi):
    import r40_check_claude as Q
    T = gs_table(max(mhi, 441))
    rng = random.Random(seed)
    primes = [p for p in range(2, mhi) if isprime(p)]
    st = Counter()
    done = 0
    while done < N and LG.budget_left() > 0:
        M = rng.randint(mlo, mhi)
        fM = R.factor(M)
        if isprime(M):
            continue
        P = set(fM)
        extra = rng.randint(1, 3)
        while len(P) < len(fM) + extra:
            P.add(rng.choice(primes[:12]))
        pool = [y for y in range(M // 7 + 1, M) if omega_big(y) >= 2 and set(R.factor(y)) <= P]
        if len(pool) < 6:
            continue
        A = tuple(sorted(rng.sample(pool, 6) + [M]))
        F = [R.factor(a) for a in A]
        e = R.e_of(F, range(7))
        size = 1
        for v in e.values():
            size *= v + 1
        if size > 4 * 10 ** 5:
            continue
        g = set(T[M]) if M <= 440 else set()
        done += 1
        st['sets'] += 1
        full = 127
        Hd = R.dp(A, M, (2, 3, 4), base=False)
        xs = set(rng.randrange(0, 10 ** 6) for _ in range(2))
        for _ in range(4):
            p = rng.choice(sorted(e))
            kk = rng.randint(1, e[p] + 1)
            x = rng.randint(1, 30) * p ** kk - rng.randint(1, M)
            if x >= 0:
                xs.add(x)
        for x in sorted(xs):
            h = Q.all_h(list(A), x, M)
            st['windows'] += 1
            hist_key = 'h%d' % h[full]
            st[hist_key] += 1
            if h[full] > Hd[full]:
                st['VIOL_C6_DP'] += 1
                print('VIOL C6', A, x, h[full], Hd[full])
            if h[full] == Hd[full]:
                st['C6_tight'] += 1
            for a in range(7):
                ma = full & ~(1 << a)
                k = R.wp_kappa(F[a], h[ma], M)
                st['C1'] += 1
                if h[full] > h[ma] + k:
                    st['VIOL_C1'] += 1
                    print('VIOL C1', A, x, a)
                if A[a] not in g and h[ma] <= 7:
                    st['C3'] += 1
                    if R.wp_kappa(F[a], 7, M) > 2:
                        st['VIOL_C3_pack'] += 1
                        print('VIOL C3 pack', A, a)
                    if h[full] > 9:
                        st['VIOL_C3'] += 1
                        print('VIOL C3', A, x, a)
                for b in range(7):
                    if b == a:
                        continue
                    mab = ma & ~(1 << b)
                    r = shared(F, b, a)
                    if r == 1 or isprime(r) or M // r >= h[mab] + 1:
                        st['C2'] += 1
                        if h[ma] > h[mab] + 1:
                            st['VIOL_C2'] += 1
                            print('VIOL C2', A, x, a, b)
                    if b > a:
                        mx = A[a] // max(F[a])
                        my = A[b] // max(F[b])
                        if 7 * mx * my <= M:
                            st['C4'] += 1
                            if h[full] > h[mab] + 3:
                                st['VIOL_C4'] += 1
                                print('VIOL C4', A, x, a, b)
                rb = shared(F, a, -1)
                if (rb == 1 or isprime(rb) or 9 * rb <= M) and h[ma] <= 8:
                    st['C5'] += 1
                    if h[full] > h[ma] + 1:
                        st['VIOL_C5'] += 1
                        print('VIOL C5', A, x, a)
    for key in sorted(st):
        print('CERT %s %d' % (key, st[key]))


def main():
    mode, allot = sys.argv[1], float(sys.argv[2])
    LG.start('nf_' + mode, allot)
    if mode == 'gs':
        mode_gs(int(sys.argv[3]))
    elif mode == 'logic':
        mode_logic(int(sys.argv[3]), int(sys.argv[4]))
    elif mode == 'cert':
        mode_cert(int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]))
    print('# cpu %.1f s' % LG.cpu())


if __name__ == '__main__':
    main()
