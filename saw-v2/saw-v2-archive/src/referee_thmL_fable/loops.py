#!/usr/bin/env python3
"""Referee code (Fable checker, 2026-12-07), written before reading src/hd_lower_*.py.

Exact counts, as polynomials in d, of non-backtracking (memory-2) closed walks at
the origin of Z^d that avoid a taboo set R, by the last step.

Method (different from a canonical-shape enumeration): for a numeric number g of
"generic" axes, run a transfer over orbits of (position, last step) under the
group of signed permutations of the generic axes.  A position is
(coords on the special axes, sorted tuple of the nonzero |coords| on generic axes).
The count for fixed walk shape is a product of falling factorials in g, so each
count is a polynomial in g of degree <= n/2, valid for every g >= 0; it is
recovered by Lagrange interpolation at g = 0..n/2 and tested at two more points.

Taboo sets (y = last backbone step = +e_0, x = the step before):
  'S': x = y,  R = {-e0, -2e0}        one special axis   (d = g + 1)
  'T': x = e1, R = {-e0, -e0-e1}      two special axes   (d = g + 2)
  'N': no taboo (all closed NBW walks, L_n)  no special axis (d = g)
Output per n: dict last-step-class -> count, classes ('s', axis, sign) or 'g'
(last step along a generic axis).
"""
import sys, json
from fractions import Fraction
from multiprocessing import Pool

SPEC = {'S': (1, {(-1,), (-2,)}), 'T': (2, {(-1, 0), (-1, -1)}), 'N': (0, set())}


def run(args):
    kind, g, nmax = args
    ns, taboo = SPEC[kind]
    origin = (tuple([0] * ns), ())
    # state: (sp, part, last) ; last = None | ('s',a,sgn) | ('g',c,dir) dir=+1 out, -1 in
    cur = {(origin[0], origin[1], None): 1}
    out = {}
    for step in range(1, nmax + 1):
        rem = nmax - step
        nxt = {}
        for (sp, part, last), cnt in cur.items():
            # special-axis steps
            for a in range(ns):
                for sgn in (1, -1):
                    if last is not None and last[0] == 's' and last[1] == a and last[2] == -sgn:
                        continue
                    l = list(sp); l[a] += sgn; nsp = tuple(l)
                    if not part and nsp in taboo:
                        continue
                    if sum(abs(v) for v in nsp) + sum(part) > rem:
                        continue
                    key = (nsp, part, ('s', a, sgn))
                    nxt[key] = nxt.get(key, 0) + cnt
            base = sum(abs(v) for v in sp) + sum(part)
            # generic steps on axes with nonzero coordinate
            for v in set(part):
                m = part.count(v)
                # outward v -> v+1
                mm = m - 1 if (last is not None and last[0] == 'g' and last[1] == v and last[2] == -1) else m
                if mm > 0 and base + 1 <= rem:
                    l = list(part); l.remove(v); l.append(v + 1); l.sort()
                    key = (sp, tuple(l), ('g', v + 1, 1))
                    nxt[key] = nxt.get(key, 0) + cnt * mm
                # inward v -> v-1
                mm = m - 1 if (last is not None and last[0] == 'g' and last[1] == v and last[2] == 1) else m
                if mm > 0 and base - 1 <= rem:
                    l = list(part); l.remove(v)
                    if v > 1:
                        l.append(v - 1); l.sort()
                    npart = tuple(l)
                    if not npart and sp in taboo:
                        continue
                    key = (sp, npart, ('g', v - 1, -1))
                    nxt[key] = nxt.get(key, 0) + cnt * mm
            # new generic axis 0 -> 1
            mm = 2 * (g - len(part))
            if last is not None and last[0] == 'g' and last[1] == 0 and last[2] == -1:
                mm -= 1
            if mm > 0 and base + 1 <= rem:
                l = list(part); l.append(1); l.sort()
                key = (sp, tuple(l), ('g', 1, 1))
                nxt[key] = nxt.get(key, 0) + cnt * mm
        cur = nxt
        res = {}
        for (sp, part, last), cnt in cur.items():
            if not part and all(v == 0 for v in sp):
                k = 'g' if last[0] == 'g' else 's%d%+d' % (last[1], last[2])
                res[k] = res.get(k, 0) + cnt
        out[step] = res
    # NOTE: the pruning by `rem` is relative to nmax, so only out[nmax] is complete.
    return kind, g, nmax, out[nmax]


def interp(xs, ys):
    """Lagrange interpolation -> list of Fraction coefficients (low to high)."""
    n = len(xs)
    coef = [Fraction(0)] * n
    for i in range(n):
        num = [Fraction(1)]
        den = Fraction(1)
        for j in range(n):
            if j == i:
                continue
            num = [Fraction(0)] + num
            for k in range(len(num) - 1):
                num[k] -= xs[j] * num[k + 1]
            den *= (xs[i] - xs[j])
        for k in range(len(num)):
            coef[k] += ys[i] * num[k] / den
    return coef


def peval(c, x):
    r = Fraction(0)
    for a in reversed(c):
        r = r * x + a
    return r


def shift(c, s):
    """coefficients of p(d - s) given coefficients of p(g), i.e. g = d - s."""
    res = [Fraction(0)] * len(c)
    for k, a in enumerate(c):
        # a * (d - s)^k
        term = [Fraction(1)]
        for _ in range(k):
            term = [Fraction(0)] + term
            for i in range(len(term) - 1):
                term[i] -= s * term[i + 1]
        for i, b in enumerate(term):
            res[i] += a * b
    return res


if __name__ == '__main__':
    NMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 16
    procs = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    jobs = []
    for kind in 'STN':
        for n in range(4, NMAX + 1, 2):
            for g in range(0, n // 2 + 3):
                jobs.append((kind, g, n))
    jobs.sort(key=lambda j: -(j[2] * 100 + j[1]))
    data = {}
    with Pool(procs) as p:
        for kind, g, n, res in p.imap_unordered(run, jobs):
            data[(kind, n, g)] = res
    polys = {}
    for kind in 'STN':
        ns = SPEC[kind][0]
        for n in range(4, NMAX + 1, 2):
            keys = sorted(set().union(*[data[(kind, n, g)].keys() for g in range(n // 2 + 3)]))
            for k in keys:
                xs = list(range(n // 2 + 1))
                ys = [Fraction(data[(kind, n, g)].get(k, 0)) for g in xs]
                c = interp(xs, ys)
                for g in (n // 2 + 1, n // 2 + 2):   # two extra points
                    assert peval(c, g) == data[(kind, n, g)].get(k, 0), (kind, n, k, g)
                cd = shift(c, ns)
                assert all(x.denominator == 1 for x in cd), (kind, n, k)
                polys['%s|%d|%s' % (kind, n, k)] = [int(x) for x in cd]
    json.dump(polys, open(sys.argv[3] if len(sys.argv) > 3 else 'loop_polys.json', 'w'), indent=0, sort_keys=True)
    print('wrote', len(polys), 'polynomials (coefficients in d, low to high)')
