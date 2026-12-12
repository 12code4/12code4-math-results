#!/usr/bin/env python3
"""Theorem QB+ end-to-end test, n = NLO..NHI with n^2 <= M <= 2n^2: exact h(A, I) (hexact.py) on the families of
e2e.py restricted to M <= 2n^2, plus sets built around every (n, M, d) where Q_d fails, and, for each set, a
hill-climb over CRT windows (centre N = prod p^k_p over the primes of prod A with 0 <= k_p <= e_p, offset t;
moves change one k_p or t; a move is kept if h does not decrease) to push h up.  Own code.
Usage: python3 -I e2e_qbplus.py NLO NHI SEED OUTPREFIX [workers] [climb_steps]"""
import sys, os, random, time
from math import gcd, prod
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from hexact import h_exact, demand
from e2e import (fam_random, fam_top, fam_smooth, fam_class3, fam_medium, fam_semiprime, fam_grid, fam_domsq,
                 windows, cls)
from c3_check import R0, admissible, slack

STEPS = 25


def qdfail_sets(n, rng):
    R, _ = R0(n)
    fails = {}
    for M in range(n * n, min(R * R, 2 * n * n + 1)):
        for d, p, u in admissible(n, M):
            ok, s = slack(n, M, d, u)
            if not ok or s < 0:
                fails.setdefault(d, []).append(M)
    out = []
    for d, Ms in sorted(fails.items()):
        for M in sorted({Ms[0], Ms[len(Ms) // 2], Ms[-1]}):
            def moddiv(a):
                return min(x for x in range(n + 1, a + 1) if a % x == 0)
            C3 = [a for a in range(2, M) if cls(a, n, M) == 3]
            core = [a for a in C3 if moddiv(a) == d]
            others = sorted([a for a in C3 if moddiv(a) != d], key=lambda a: (-gcd(moddiv(a), d), rng.random()))
            A = [M] + (core + others)[:n - 1]
            if len(A) < n:
                A += rng.sample([a for a in range(2, M) if a not in A], n - len(A))
            out.append((f'qdfail d={d}', A))
            # variant: core + medium values / products (mix class 2 and class 3)
            Y = M / n
            med = [v for v in range(1, M) if Y / 2 < v <= Y and v not in A]
            B = [M] + core[:n // 2] + rng.sample(med, min(len(med), n - 1 - len(core[:n // 2])))
            if len(B) < n:
                B += rng.sample([a for a in range(2, M) if a not in B], n - len(B))
            out.append((f'qdfail+medium d={d}', B))
    return out


def sets_for(n, rng):
    out = []
    Ms = sorted({n * n, n * n + 1, n * n + n // 2, n * n + n, (n + 1) ** 2, (11 * n * n) // 10, (5 * n * n) // 4,
                 (3 * n * n) // 2, (7 * n * n) // 4, 2 * n * n})
    for M in Ms:
        out.append(('random', fam_random(n, M, rng)))
        out.append(('top', fam_top(n, M, rng)))
        out.append(('smooth-top', fam_smooth(n, M, rng, 'top')))
        out.append(('smooth-rand', fam_smooth(n, M, rng, 'rand')))
        out.append(('class3-grouped', fam_class3(n, M, rng, 'grouped')))
        out.append(('class3-rand', fam_class3(n, M, rng, 'rand')))
        out.append(('medium', fam_medium(n, M, rng)))
    for c in (1.0, 1.1, 1.3, 1.6, 2.0):
        out.append((f'semiprime-top c={c}', fam_semiprime(n, c, rng, 'top')))
        out.append((f'semiprime-rand c={c}', fam_semiprime(n, c, rng, 'rand')))
        g = fam_grid(n, c, rng)
        if g:
            out.append((f'grid c={c}', g))
    for v in (n, n + 1, n + 2, n + 3):
        for var in (0, 1, 2):
            out.append((f'domsq v={v} var={var}', fam_domsq(n, v, var)))
    out += qdfail_sets(n, rng)
    return out


def climb(A, lo0, h0, rng, steps):
    M = max(A)
    e = demand(A)
    ps = list(e)
    ks = {p: 0 for p in ps}
    t = rng.randrange(M)
    best = (h0, lo0)
    cur_h = -1
    for s in range(steps):
        ks2, t2 = dict(ks), t
        r = rng.random()
        if r < 0.7:
            p = rng.choice(ps)
            ks2[p] = rng.randint(0, e[p])
        else:
            t2 = rng.randrange(M)
        N = prod(p ** k for p, k in ks2.items())
        lo = max(1, N * rng.randint(1, 10 ** 6) - t2)
        h, opt, B, nt, npr = h_exact(A, lo)
        if h >= cur_h:
            ks, t, cur_h = ks2, t2, h
        if h > best[0]:
            best = (h, lo)
    return best


def work(args):
    n, seed = args
    rng = random.Random(seed * 7919 + n)
    rows = []
    for fam, A in sets_for(n, rng):
        A = sorted(set(A))
        if len(A) != n or max(A) < n * n or max(A) > 2 * n * n or min(A) < 2:
            continue
        M = max(A)
        bh = (-1, None, None)
        for wname, lo in windows(A, rng):
            h, opt, B, nt, npr = h_exact(A, lo)
            assert opt
            rows.append((n, fam, M, wname, h, lo, ' '.join(map(str, A))))
            if h > bh[0]:
                bh = (h, lo, wname)
        ch, clo = climb(A, bh[1], bh[0], rng, STEPS)
        rows.append((n, fam, M, f'climb({STEPS})', ch, clo, ' '.join(map(str, A))))
    return rows


if __name__ == '__main__':
    nlo, nhi, seed, outp = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    workers = int(sys.argv[5]) if len(sys.argv) > 5 else 4
    if len(sys.argv) > 6:
        STEPS = int(sys.argv[6])
    t0 = time.time()
    allrows = []
    with Pool(workers) as pool:
        for rows in pool.imap_unordered(work, [(n, seed) for n in range(nhi, nlo - 1, -1)]):
            allrows.extend(rows)
            print(f"n={rows[0][0]} done ({len(rows)} rows) at {time.time()-t0:.0f}s", flush=True)
    allrows.sort(key=lambda r: (r[0], r[1], str(r[3])))
    with open(outp + '.tsv', 'w') as f:
        f.write('n\tfamily\tM\twindow\th\tlo\tA\n')
        for r in allrows:
            f.write('\t'.join(map(str, r)) + '\n')
    viol = [r for r in allrows if r[4] > 2 * r[0]]
    lines = [f"rows (instances incl. one climb result per set): {len(allrows)}; {time.time()-t0:.0f}s, {workers} workers, climb steps {STEPS}",
             f"VIOLATIONS h > 2n: {len(viol)}"] + ['  ' + '\t'.join(map(str, r)) for r in viol]
    lines.append("per n: max h (2n - max h) [family; window; M]; max h over qdfail sets; max h/n")
    for n in range(nlo, nhi + 1):
        rr = [r for r in allrows if r[0] == n]
        if not rr:
            continue
        m = max(rr, key=lambda r: r[4])
        q = [r for r in rr if r[1].startswith('qdfail')]
        qm = max((r[4] for r in q), default=None)
        lines.append(f"n={n}: max h={m[4]} (2n-h={2*n-m[4]}) [{m[1]}; {m[3]}; M={m[2]}]; qdfail sets: {len(set(r[6] for r in q))}, max h {qm}; {len(rr)} rows")
    with open(outp + '_summary.txt', 'w') as f:
        f.write('\n'.join(lines) + '\n')
    print('\n'.join(lines))
