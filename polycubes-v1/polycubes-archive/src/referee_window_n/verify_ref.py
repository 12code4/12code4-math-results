"""Exact check of a lead certificate against the referee's own type system.
usage: verify_ref.py d certfile.json.gz"""
import sys, json, gzip, time, pickle, os
from fractions import Fraction
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ref_types import RefN, build_flat

d = int(sys.argv[1]); fn = sys.argv[2]
c = json.load(gzip.open(fn, 'rt'))
assert c['d'] == d
xn, xd, Uden = c['x_num'], c['x_den'], c['U_den']
ftypes = [(K, tuple(A)) for K, A in c['types']]
fU = dict(zip(ftypes, c['U_num']))
assert len(fU) == len(ftypes), 'duplicate types in file'
print(f'file {fn}: x={xn}/{xd} 1/x={xd/xn:.7f} U_den=2^{Uden.bit_length()-1} types={len(ftypes)}')
cache = f'/tmp/ref_flat{d}.pkl.gz'
if os.path.exists(cache):
    F = pickle.load(gzip.open(cache))
else:
    F = build_flat(RefN(d))
order = F['order']
print('own closure types:', len(order), 'slots', F['nslot'], 'transitions', sum(len(s[0]) for s in F['stages']))
missing = [t for t in order if t not in fU]
extra = [t for t in ftypes if t not in F['idx']]
print('types reachable but missing a U in file:', len(missing), '; file types not reachable:', len(extra))
assert not missing
U = [fU[t] for t in order]
assert all(u > 0 for u in U), 'nonpositive U'
print('U>0: ok; min U =', min(U) / Uden)
# file's root list consistency (not needed for validity, root types are re-derived)
froots = set(ftypes[i] for i in c['root_types'])
print('file root_types == own root types:', froots == set(F['roots']))
# exact DP: V[slot] integer, denominator Uden^depth
t0 = time.time()
V = [0] * F['nslot']
for s in F['start']:
    V[s] = 1
for j, (src, dst, ch) in enumerate(F['stages']):
    for a, b, k in zip(src, dst, ch):
        V[b] += V[a] * U[k]
tot = [0] * len(order)
for sl, ti in F['finals']:
    tot[ti] += V[sl]
fails = 0; worst = Fraction(0); worst_t = None
for ti, (K, A) in enumerate(order):
    dep = bin(K).count('1')
    # check x * tot / Uden^dep <= U/Uden
    lhs = xn * tot[ti] * Uden
    rhs = xd * U[ti] * Uden ** dep
    if lhs > rhs:
        fails += 1
    r = Fraction(lhs, rhs)
    if r > worst:
        worst, worst_t = r, (K, A)
print(f'x*Phi(U) <= U: failures {fails} of {len(order)}; max ratio {float(worst):.12f} at {worst_t} ({time.time()-t0:.0f}s)')
gf = sum(Fraction(fU[t], Uden) for t in set(F['roots']))
print('GF of N-trees at x <= sum over root types of U =', float(gf))
print('VERDICT:', 'VALID' if fails == 0 else 'INVALID', f'growth(a_N) <= {xd}/{xn} = {xd/xn:.7f}')
