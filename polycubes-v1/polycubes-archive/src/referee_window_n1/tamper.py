"""Tamper tests for ref1.py: write corrupted copies of a certificate and re-verify."""
import sys, gzip, json
from fractions import Fraction
from ref1 import Ref, closure, phi_num, main
fn, d, out = sys.argv[1], int(sys.argv[2]), sys.argv[3]
C = json.load(gzip.open(fn, 'rt'))
R = Ref(d); order, idx, _ = closure(R)
U = {(K, tuple(A)): u for (K, A), u in zip(C['types'], C['U_num'])}
xn, xd, Den = C['x_num'], C['x_den'], C['U_den']
best = max(order, key=lambda T: Fraction(xn * phi_num(R, T, U, Den) * Den, U[T] * xd * Den ** bin(T[0]).count('1')))
j = [ (K, tuple(A)) for K, A in C['types']].index(best)
C1 = dict(C); C1['U_num'] = list(C['U_num']); C1['U_num'][j] -= C1['U_num'][j] // 10**6
json.dump(C1, gzip.open(out + '.lowU.json.gz', 'wt'))
C2 = dict(C); C2['x_den'] = C['x_den'] - 1
json.dump(C2, gzip.open(out + '.xup.json.gz', 'wt'))
# drop a non-root, non-leaf type
roots = set(R.root_types())
k = next(i for i, (K, A) in enumerate(C['types']) if (K, tuple(A)) not in roots and K)
C3 = dict(C); C3['types'] = [t for i, t in enumerate(C['types']) if i != k]; C3['U_num'] = [u for i, u in enumerate(C['U_num']) if i != k]
json.dump(C3, gzip.open(out + '.drop.json.gz', 'wt'))
print("wrote 3 tampered copies; max-ratio type", best)
