#!/usr/bin/env python3
"""A1: exact Collatz-Wielandt check of a stored Theorem-H certificate, written from the
statement in notes/z3-lower-opus.md Thm 2, independent of src/z3_certify.py.

For every state s:  sum_t mult_t * ceil(w_up(s,e_t)^p * 2^SH) * x[dst_t]  <=  lambda * 2^SH * x_s
(all exact integers / rationals; w_up taken as the exact rational value of the stored double).
Then mu >= (2d-1)*((2d-1)/lambda)^(1/(p-1)), checked as: claim c is valid iff
c^(p-1) * lambda <= (2d-1)^p  (exact rational arithmetic).

Also reports the slack: the largest uniform relative inflation (1+eps) of all weights
w -> w(1+eps) for which T_p x <= lambda x would still hold, i.e. (1+eps)^p <= min_s lam*x_s/(Tx)_s.
Usage: python3 -I a1_cw_check.py DIR [claimed_mu]
"""
import sys, gzip, json
from fractions import Fraction
from math import floor


def rd(path):
    with gzip.open(path, 'rt') as f:
        return f.read().split('\n')


def main(dirn, claim=None):
    meta = json.load(open(dirn + '/meta.json'))
    d, k, p, SH = meta['d'], meta['k'], meta['p'], meta['SH']
    lam = Fraction(int(meta['lambda_num']), int(meta['lambda_den']))
    states = rd(dirn + '/states.txt.gz')
    if states and states[-1] == '' and len(states) == meta['states'] + 1:
        states = states[:-1]
    n = len(states)
    assert n == meta['states'], (n, meta['states'])
    xs = [l for l in rd(dirn + '/x.txt.gz') if l.strip()]
    x = [int(l) for l in xs]
    assert len(x) == n and all(v > 0 for v in x)
    W = {}
    for l in rd(dirn + '/weights.txt.gz'):
        if not l.strip():
            continue
        i, e, h = l.split('\t')
        key = (int(i), tuple(int(c) for c in e.split(',')))
        assert key not in W, key
        W[key] = float.fromhex(h)
    T = []
    for l in rd(dirn + '/trans.txt.gz'):
        if not l.strip():
            continue
        s, t, m, e = l.split('\t')
        T.append((int(s), int(t), int(m), tuple(int(c) for c in e.split(','))))
    assert len(T) == meta['transitions']
    # integer weights, exact ceiling of (exact rational of double)^p * 2^SH
    cache = {}
    def wint(key):
        if key not in cache:
            w = W[key]
            assert w > 0 and w == w
            num, den = w.as_integer_ratio()
            N = (num ** p) << SH
            D = den ** p
            cache[key] = -((-N) // D)          # exact ceil
        return cache[key]
    row = [0] * n
    rowmult = [0] * n
    for s, t, m, e in T:
        assert 0 <= s < n and 0 <= t < n and m >= 1
        assert (s, e) in W, ('missing weight', s, e)
        row[s] += m * wint((s, e)) * x[t]
        rowmult[s] += m
    ok = True
    worst = None
    for s in range(n):
        lhs = row[s] * lam.denominator
        rhs = lam.numerator * (x[s] << SH)
        if lhs > rhs:
            ok = False
            print('VIOLATION at state', s, states[s])
        if row[s] > 0:
            r = Fraction(lam.numerator * (x[s] << SH), lam.denominator * row[s])
            if worst is None or r < worst[0]:
                worst = (r, s)
    print(f'dir={dirn} d={d} k={k} p={p} states={n} trans={len(T)} weights={len(W)}')
    print('sum of mult per state: min', min(rowmult[1:] or [0]), 'max', max(rowmult), 'root', rowmult[0])
    print('weights used by transitions:', len(cache), 'of', len(W))
    print('CW inequality holds for all states:', ok)
    import mpmath
    mpmath.mp.dps = 50
    r = worst[0]
    eps = mpmath.power(mpmath.mpf(r.numerator) / r.denominator, mpmath.mpf(1) / p) - 1
    print('min_s lam*x_s/(Tx)_s =', mpmath.nstr(mpmath.mpf(r.numerator) / r.denominator, 20),
          'at state', worst[1], '-> uniform relative weight slack eps =', mpmath.nstr(eps, 6))
    lamf = mpmath.mpf(lam.numerator) / lam.denominator
    q = 2 * d - 1
    mu = q * mpmath.power(q / lamf, mpmath.mpf(1) / (p - 1))
    print('lambda =', mpmath.nstr(lamf, 25))
    print('mu bound (50 digits) =', mpmath.nstr(mu, 30))
    # exact rational check of claim(s)
    claims = []
    if claim:
        claims.append(Fraction(claim))
    claims.append(Fraction(meta['mu_lower_end']))
    for c in claims:
        valid = c ** (p - 1) * lam <= Fraction(q) ** p
        print(f'claim mu >= {c} (={float(c)!r}) exact-rational valid: {valid}')
    # also the claim + 1e-9 must fail if the truncation is tight
    if claim:
        c2 = Fraction(claim) + Fraction(1, 10 ** 9)
        print(f'claim+1e-9 valid: {c2 ** (p - 1) * lam <= Fraction(q) ** p} (expected False if digits are tight)')
        c = Fraction(claim)
        lmax = Fraction(q) ** p / c ** (p - 1)
        rr = mpmath.mpf(lmax.numerator) / lmax.denominator / lamf
        print('largest lambda keeping the claim: lambda_max/lambda - 1 =', mpmath.nstr(rr - 1, 6),
              '; uniform relative weight inflation tolerated by the claim =', mpmath.nstr(mpmath.power(rr, mpmath.mpf(1) / p) - 1, 6))
    return ok


if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else None)
