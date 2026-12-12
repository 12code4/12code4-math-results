"""Verify a certificate file (any author) with the lead's builder and exact check. usage: verify_other.py file mode"""
import sys, json, gzip, time
import fast_n, certify_n
fn, mode = sys.argv[1], sys.argv[2]
c = json.load(gzip.open(fn, 'rt')); d = c['d']
S = fast_n.build(d, mode, verbose=True)
key = {(K, tuple(A)): i for i, (K, A) in enumerate(c['types'])}
mine = [(K, tuple(A)) for K, A in S['types']]
missing = [t for t in mine if t not in key]
print(f'file types {len(key)}, my reachable types {len(mine)}, missing from file {len(missing)}, extra in file {len(key) - (len(mine) - len(missing))}')
assert not missing
D = c['U_den']; k = D.bit_length() - 1; assert D == 1 << k
Unum = [c['U_num'][key[t]] for t in mine]
assert min(Unum) > 0
myroots = sorted(mine[i] for i in S['root_ids']); froots = sorted((c['types'][i][0], tuple(c['types'][i][1])) for i in c['root_types'])
print('root types equal:', myroots == froots, len(myroots))
t = time.time()
fails, worst = certify_n.exact_check(S, c['x_num'], c['x_den'], Unum, k)
print(f"x = {c['x_num']}/{c['x_den']} (1/x = {c['x_den']/c['x_num']:.7f}): failures {fails} of {len(mine)}, max x*Phi/U = {worst:.10f} ({time.time()-t:.0f}s)")
print('VERDICT:', 'VALID' if fails == 0 and myroots == froots else 'INVALID')
