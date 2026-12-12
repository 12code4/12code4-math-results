#!/usr/bin/env python3
"""End-to-end test of Theorem QB: exact h(A, I) (hexact.py, MILP + integer cover check) on adversarial and random
n-sets with M = max A >= n^2, several windows each.  Own code.
Usage: python3 -I e2e.py NLO NHI SEED OUTPREFIX [workers]
Writes OUTPREFIX.tsv (one line per instance) and OUTPREFIX_summary.txt."""
import sys, os, random, time
from math import gcd, isqrt, prod
from functools import reduce
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from hexact import h_exact, factor


NCRT = int(os.environ.get('QB_NCRT', '8'))


def lcm(a, b):
    return a * b // gcd(a, b)


def lcm_list(xs):
    return reduce(lcm, xs, 1)


def primes_between(a, b):
    return [p for p in range(max(2, a), b + 1) if all(p % r for r in range(2, isqrt(p) + 1))]


def largest_pf(m):
    return max(factor(m)) if m > 1 else 1


def cls(a, n, M):
    """class of a (note Section 2): 1 if a prime > Y = M/n; 2 if a = uv, u <= v <= Y; else 3."""
    if largest_pf(a) * n > M:
        return 1
    for u in range(1, isqrt(a) + 1):
        if a % u == 0 and (a // u) * n <= M:
            return 2
    return 3


def fam_random(n, M, rng):
    return [M] + rng.sample(range(2, M), n - 1)


def fam_top(n, M, rng):
    return list(range(M - n + 1, M + 1))


def fam_smooth(n, M, rng, pick='top'):
    for y in [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47]:
        S = [a for a in range(2, M) if largest_pf(a) <= y]
        if len(S) >= n - 1:
            break
    if pick == 'top':
        chosen = S[-(n - 1):]
    else:
        chosen = rng.sample(S, n - 1)
    return [M] + chosen


def fam_hcn_divisors(n, M, rng):
    # H = number in [M, 2M] with most divisors; A = n largest divisors of H (fill with smooth numbers if needed)
    best = max(range(M, 2 * M + 1), key=lambda h: (sum(1 for d in range(1, isqrt(h) + 1) if h % d == 0), -h))
    divs = sorted({d for k in range(1, isqrt(best) + 1) if best % k == 0 for d in (k, best // k)} - {1})
    A = divs[-n:]
    if len(A) < n:
        extra = [a for a in range(best - 1, 1, -1) if largest_pf(a) <= 7 and a not in A]
        A = A + extra[:n - len(A)]
    return A


def fam_semiprime(n, c, rng, mode='top'):
    """products p*q (p <= q, squares included) of primes near sqrt(M0), M0 = c n^2; n of them; M = max."""
    M0 = int(c * n * n)
    R = isqrt(M0)
    lam = 1.05
    while True:
        P = primes_between(int(R / lam), int(R * lam) + 1)
        prods = sorted({p * q for i, p in enumerate(P) for q in P[i:] if p * q <= M0})
        if len(prods) >= n:
            break
        lam += 0.05
    if mode == 'top':
        A = prods[-n:]
    else:
        A = rng.sample(prods, n)
    if max(A) < n * n:
        A = prods[-n:]
    return A


def fam_grid(n, c, rng):
    """Denis/Erdos-Suranyi style: A = P x Q products, P = k primes just below sqrt(M0), Q = l primes just above,
    k*l = n (k as close to sqrt(n) as possible); M = max."""
    M0 = int(c * n * n)
    R = isqrt(M0)
    k = max(d for d in range(1, isqrt(n) + 1) if n % d == 0)
    l = n // k
    if k == 1:
        return None
    below = [p for p in primes_between(2, R)][-k:]
    above = primes_between(R + 1, 3 * R)[:l]
    A = [p * q for p in below for q in above]
    return A


def fam_domsq(n, v, variant):
    if variant == 0:
        return [v * j for j in range(1, n + 1)]                 # {v, 2v, ..., nv}, M = nv
    if variant == 1:
        return [v * j for j in range(1, n)] + [v * v]           # M = v^2
    if variant == 2:
        return [v * j for j in range(2, n + 1)] + [v * v] if v > n else [v * j for j in range(1, n + 1)]


def fam_class3(n, M, rng, mode):
    C3 = [a for a in range(2, M) if cls(a, n, M) == 3]
    if mode == 'grouped':
        # group by modulus d (least divisor > n); take the moduli with most elements first, prefer shared gcds
        def mod_d(a):
            return min(dd for dd in range(n + 1, a + 1) if a % dd == 0)
        groups = {}
        for a in C3:
            groups.setdefault(mod_d(a), []).append(a)
        order = sorted(groups, key=lambda d: (-len(groups[d]), d))
        A = []
        for d in order:
            for a in groups[d]:
                if len(A) < n - 1:
                    A.append(a)
        rest = [a for a in C3 if a not in A]
    else:
        A = rng.sample(C3, min(n - 1, len(C3)))
    if len(A) < n - 1:
        pool = [a for a in range(2, M) if a not in A]
        A += rng.sample(pool, n - 1 - len(A))
    return [M] + A


def fam_medium(n, M, rng):
    """products of two medium values (Y/2, Y] and medium values themselves; plus M."""
    Y = M / n
    med = [v for v in range(1, M + 1) if Y / 2 < v <= Y]
    prods = sorted({u * v for i, u in enumerate(med) for v in med[i:] if u * v < M})
    pool = sorted(set(prods) | set(med))
    A = rng.sample(pool, min(n - 1, len(pool)))
    if len(A) < n - 1:
        A += rng.sample([a for a in range(2, M) if a not in A], n - 1 - len(A))
    return [M] + A


def windows(A, rng, extra_centres=()):
    M = max(A)
    L = lcm_list(A)
    W = [('X=0', 1), ('random', rng.randint(10 ** 6, 10 ** 18)), ('ctr lcmA', L - M // 2),
         ('start lcmA+1', L + 1), ('end at lcmA', L - M + 1)]
    n = len(A)
    W.append(('ctr lcm(1..n)', lcm_list(range(1, n + 1)) - M // 2))
    for k in range(2):
        S = rng.sample(A, max(2, len(A) // 2))
        W.append((f'ctr lcm(half A)#{k}', lcm_list(S) - M // 2))
    # centre at prod over primes of A of p^2 (Erdos-Suranyi type) and at the radical
    ps = sorted({p for a in A for p in factor(a)})
    W.append(('ctr prod p^2', prod(p * p for p in ps) - M // 2))
    W.append(('ctr rad', prod(ps) - M // 2))
    # random CRT centres: N divisible by a random selection of prime powers p^k (k <= demand)
    from hexact import demand
    e = demand(A)
    for k in range(NCRT):
        N = 1
        for p, ep in e.items():
            if rng.random() < 0.6:
                N *= p ** rng.randint(1, ep)
        W.append((f'ctr CRT#{k}', N - M // 2 + rng.randint(-2, 2)))
    W.append(('ctr prod p^min(2,e) (p<=sqrtM), q (q>sqrtM)',
              prod(p ** (min(2, ep) if p * p <= M else 1) for p, ep in e.items()) - M // 2))
    for name, N in extra_centres:
        W.append((name, N - M // 2))
    return [(nm, max(1, lo)) for nm, lo in W]


def instances(n, rng):
    out = []
    Ms = sorted({n * n, n * n + 1, n * n + (n + 1) // 2, (n + 1) ** 2 - 1, (5 * n * n) // 4, 2 * n * n})
    for M in Ms:
        out.append(('random', fam_random(n, M, rng)))
        out.append(('top', fam_top(n, M, rng)))
        out.append(('smooth-top', fam_smooth(n, M, rng, 'top')))
        out.append(('smooth-rand', fam_smooth(n, M, rng, 'rand')))
        out.append(('class3-grouped', fam_class3(n, M, rng, 'grouped')))
        out.append(('class3-rand', fam_class3(n, M, rng, 'rand')))
        out.append(('medium', fam_medium(n, M, rng)))
    out.append(('hcn-divisors', fam_hcn_divisors(n, n * n, rng)))
    for c in (1.0, 1.1, 1.5, 2.0, 4.0):
        out.append((f'semiprime-top c={c}', fam_semiprime(n, c, rng, 'top')))
        out.append((f'semiprime-rand c={c}', fam_semiprime(n, c, rng, 'rand')))
    for c in (1.0, 1.2, 2.0, 4.0, 9.0, 16.0):
        g = fam_grid(n, c, rng)
        if g:
            out.append((f'grid c={c}', g))
    for v in (n, n + 1, n + 2, n + 5):
        for var in (0, 1, 2):
            out.append((f'domsq v={v} var={var}', fam_domsq(n, v, var)))
    return out


def work(args):
    n, seed = args
    rng = random.Random(seed * 1000 + n)
    rows = []
    for fam, A in instances(n, rng):
        A = sorted(set(A))
        if len(A) != n or max(A) < n * n or min(A) < 2:
            rows.append((n, fam, None, None, 'SKIP', None, None, None, str(A)))
            continue
        M = max(A)
        for wname, lo in windows(A, rng):
            t0 = time.time()
            h, opt, B, nt, npr = h_exact(A, lo, time_limit=120)
            rows.append((n, fam, M, wname, h, opt, round(time.time() - t0, 3), lo, ' '.join(map(str, A))))
    return rows


if __name__ == '__main__':
    nlo, nhi, seed, outp = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    workers = int(sys.argv[5]) if len(sys.argv) > 5 else 4
    t0 = time.time()
    with Pool(workers) as pool:
        allrows = []
        for rows in pool.imap_unordered(work, [(n, seed) for n in range(nhi, nlo - 1, -1)]):
            allrows.extend(rows)
            print(f"n={rows[0][0]} done ({len(rows)} instances) at {time.time()-t0:.0f}s", flush=True)
    allrows.sort(key=lambda r: (r[0], r[1], str(r[3])))
    with open(outp + '.tsv', 'w') as f:
        f.write('n\tfamily\tM\twindow\th\toptimal\tsec\tlo\tA\n')
        for r in allrows:
            f.write('\t'.join(map(str, r)) + '\n')
    lines = []
    viol = [r for r in allrows if r[4] != 'SKIP' and r[4] > 2 * r[0]]
    nonopt = [r for r in allrows if r[4] != 'SKIP' and not r[5]]
    skips = [r for r in allrows if r[4] == 'SKIP']
    lines.append(f"instances: {len(allrows) - len(skips)} solved, {len(skips)} skipped (family gave |A| != n or M < n^2), "
                 f"non-optimal (time limit): {len(nonopt)}; total {time.time()-t0:.0f}s, {workers} workers")
    lines.append(f"VIOLATIONS h > 2n: {len(viol)}")
    for r in viol:
        lines.append('  ' + '\t'.join(map(str, r)))
    lines.append("per n: max h, 2n - max h, family/window of the max, #instances, mean h/n")
    for n in range(nlo, nhi + 1):
        rr = [r for r in allrows if r[0] == n and r[4] != 'SKIP']
        if not rr:
            continue
        m = max(rr, key=lambda r: r[4])
        lines.append(f"n={n}: max h={m[4]} (2n-h={2*n-m[4]}) [{m[1]}; {m[3]}; M={m[2]}], {len(rr)} inst, "
                     f"mean h/n={sum(r[4] for r in rr)/len(rr)/n:.3f}")
    fams = sorted({r[1].split(' ')[0] for r in allrows})
    lines.append("per family: max (h - n)/n and max h/n")
    for fm in fams:
        rr = [r for r in allrows if r[1].split(' ')[0] == fm and r[4] != 'SKIP']
        if rr:
            m = max(rr, key=lambda r: r[4] / r[0])
            lines.append(f"  {fm}: {len(rr)} inst, max h/n = {m[4]/m[0]:.3f} at n={m[0]}, M={m[2]}, {m[3]}")
    with open(outp + '_summary.txt', 'w') as f:
        f.write('\n'.join(lines) + '\n')
    print('\n'.join(lines))
