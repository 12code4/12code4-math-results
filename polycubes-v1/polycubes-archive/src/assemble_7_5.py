"""Corollary (all-d constant 7/5): for every d >= 2, lambda_d <= (2d-3)e + 7e/(5d).
Assembled from bounds already proved and verified (no new certificates):
  d = 2: window grammar, lambda_2 <= 115251/25000 = 4.61004   (results/window-check-cert-d2.json.gz)
  d = 3: window grammar, lambda_3 <= 9.2620 (Theorem W)        (results/window-check-cert-d3.json.gz, 9.26197)
  d = 4..12: Theorem 1 certificates                           (results/certs-d2-12.json)
  d >= 13: Theorem 2, lambda_d <= (2d-3)e + 53e/(48d) + 15e/(4d^2), and 53/48 + 15/(4d) <= 7/5 iff d >= 3600/284.
e is enclosed with Arb (python-flint); comparisons are certain (ball strictly below)."""
import json, gzip
from fractions import Fraction as Fr
from flint import arb, ctx
ctx.prec = 200
E = arb(1).exp()

def target(d):
    return (2 * d - 3) * E + 7 * E / (5 * d)

def ok(val, d):
    t = target(d)
    margin = t - arb(val.numerator) / val.denominator
    assert margin > 0, (d, val, t)
    K = (arb(val.numerator) / val.denominator - (2 * d - 3) * E) * 2 * d / E
    return margin, K

rows = []
c2 = json.load(gzip.open('results/window-check-cert-d2.json.gz'))
v = 1 / Fr(c2['x']); rows.append((2, 'window cert', v) + ok(v, 2))
rows.append((3, 'window, Theorem W', Fr(92620, 10000)) + ok(Fr(92620, 10000), 3))
c3 = json.load(gzip.open('results/window-check-cert-d3.json.gz'))
assert 1 / Fr(c3['x']) <= Fr(92620, 10000)
for c in json.load(open('results/certs-d2-12.json')):
    d = c['d']
    if 4 <= d <= 12:
        v = Fr(c['bound_1_over_x']); rows.append((d, 'Theorem 1 cert', v) + ok(v, d))
# d >= 13: 53/48 + 15/(4d) <= 7/5
assert Fr(53, 48) + Fr(15, 4 * 13) <= Fr(7, 5)
dmin = Fr(15, 4) / (Fr(7, 5) - Fr(53, 48))
for d, src, v, m, K in rows:
    print(f"d={d:2d}  {src:18s} bound {float(v):.6f}  target {float(target(d).mid()):.6f}  margin {float(m.mid()):.6f}  K={float(K.mid()):.4f}")
print(f"d >= 13: Theorem 2 gives K <= 53/24 + 15/(2d) <= 14/5 since d >= {float(dmin):.4f}; at d = 13, K <= {float(Fr(53,24)+Fr(15,26)):.4f}")
print("ALL d >= 2: lambda_d <= (2d-3)e + 7e/(5d)  [checked]")
