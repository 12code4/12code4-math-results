#!/usr/bin/env python3
"""Referee A: exact Collatz-Wielandt check of a Theorem-H certificate.
Usage: cw_check.py CERTDIR CLAIMED_DECIMAL"""
import sys, gzip, json
from fractions import Fraction
from decimal import Decimal
import mpmath

cert, claimed = sys.argv[1], sys.argv[2]
meta = json.load(open(cert + '/meta.json'))
d, k, p, SH = meta['d'], meta['k'], meta['p'], meta['SH']
lam = Fraction(int(meta['lambda_num']), int(meta['lambda_den']))
print('meta', d, k, p, SH, 'lambda =', float(lam))
assert isinstance(p, int) and p >= 2

nstates = sum(1 for _ in gzip.open(cert + '/states.txt.gz', 'rt'))
xs = [int(l) for l in gzip.open(cert + '/x.txt.gz', 'rt')]
assert len(xs) == nstates, (len(xs), nstates)
assert all(v > 0 for v in xs), 'nonpositive x'
print('states', nstates, 'all x>0; min x', min(xs), 'max x', max(xs))

def Wint(h):
    # exact ceil(w^p * 2^SH) for w = float.fromhex(h) (exact dyadic)
    fr = Fraction(float.fromhex(h))
    assert fr > 0
    n, dd = fr.numerator, fr.denominator  # dd is power of 2
    num = n ** p * (1 << SH)
    den = dd ** p
    return -((-num) // den)

wcache = {}
weights = {}
for line in gzip.open(cert + '/weights.txt.gz', 'rt'):
    i, e, h = line.rstrip('\n').split('\t')
    key = (int(i), e)
    assert key not in weights, 'duplicate weight ' + str(key)
    if h not in wcache:
        wcache[h] = Wint(h)
    weights[key] = wcache[h]
print('weight lines', len(weights), 'distinct values', len(wcache))

rows = [0] * nstates
ntr = 0
seen = set()
for line in gzip.open(cert + '/trans.txt.gz', 'rt'):
    s, t, m, e = line.rstrip('\n').split('\t')
    s, t, m = int(s), int(t), int(m)
    assert 0 <= s < nstates and 0 <= t < nstates and m >= 1
    assert (s, e) not in seen, 'duplicate (src,step) ' + str((s, e))
    seen.add((s, e))
    rows[s] += m * weights[(s, e)] * xs[t]
    ntr += 1
print('transitions', ntr)
# check (T x)_s * lam_den <= lam_num * 2^SH * x_s exactly
worst = Fraction(0)
bad = 0
for s in range(nstates):
    r = Fraction(rows[s], (1 << SH) * xs[s])
    if r > worst:
        worst = r
    if r > lam:
        bad += 1
print('rows violating', bad)
print('max_s (Tx)_s/x_s =', worst, '\n  float', float(worst))
print('equals stored lambda:', worst == lam, ' <= stored:', worst <= lam)
# rows with no transitions?
print('states with zero row:', sum(1 for r in rows if r == 0))

# final bound with stored lam: exact comparison c^(p-1)*lam <= (2d-1)^p
c = Fraction(Decimal(claimed))
q = 2 * d - 1
ok = c ** (p - 1) * lam <= Fraction(q) ** p
print('exact check claimed', claimed, '<= (2d-1)((2d-1)/lam)^(1/(p-1)):', ok)
mpmath.mp.dps = 50
L = mpmath.mpf(lam.numerator) / lam.denominator
B = q * (q / L) ** (mpmath.mpf(1) / (p - 1))
print('bound (50 dps) =', mpmath.nstr(B, 40))
print('margin over claim =', mpmath.nstr(B - mpmath.mpf(claimed), 5))
