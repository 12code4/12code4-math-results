"""Exact certificate for the N-grammar: x*Phi(U) <= U with U = U_num / 2^60 (Python integers).
usage: certify_n.py d g_cert g_fp [Ufile]   (g_fp < g_cert: float fixed point taken at x = 1/g_fp)"""
import sys, json, gzip, time, math, numpy as np
from fractions import Fraction
sys.path.insert(0, '.')
import fast_n, newton

def exact_check(S, xn, xd, Unum, k):
    # slot values as integers with denominator 2^(k*depth)
    V = [0] * S['nslots']; depth = [0] * S['nslots']
    for s in S['start_slot'].tolist(): V[s] = 1
    for j, (src, dst, ch) in enumerate(S['stages']):
        for a, b, c in zip(src.tolist(), dst.tolist(), ch.tolist()):
            V[b] += V[a] * Unum[c]; depth[b] = j + 1
    tot = [0] * len(Unum); dep = [None] * len(Unum)
    for s, t in zip(S['final_slot'].tolist(), S['final_type'].tolist()):
        if dep[t] is None: dep[t] = depth[s]
        assert dep[t] == depth[s]
        tot[t] += V[s]
    worst = 0.0; fails = 0
    for t in range(len(Unum)):
        # x*tot/2^(k*dep) <= Unum/2^k  <=>  xn*tot*2^k <= Unum*xd*2^(k*dep)
        lhs = xn * tot[t] * (1 << k); rhs = Unum[t] * xd * (1 << (k * dep[t]))
        if lhs > rhs: fails += 1
        worst = max(worst, lhs / rhs)
    return fails, worst

if __name__ == '__main__':
    d = int(sys.argv[1]); gc = Fraction(sys.argv[2]); gfp = float(sys.argv[3])
    S = fast_n.build(d, 'N', verbose=False)
    U = np.load(sys.argv[4]) if len(sys.argv) > 4 else None
    U = newton.fixed_point(S, 1 / gfp, U0=U, plain=0 if U is not None else 300, newton=30)
    assert U is not None and U.min() > 0
    k = 60
    Unum = [int(math.ceil(u * 2 ** k)) for u in U.tolist()]
    x = 1 / gc; t = time.time()
    fails, worst = exact_check(S, x.numerator, x.denominator, Unum, k)
    print(f'd={d} x={x} (1/x={float(gc)}) types={len(Unum)} failures={fails} max x*Phi/U={worst:.10f} ({time.time()-t:.0f}s)', flush=True)
    assert fails == 0
    root = list(S['root_ids'])
    out = {"d": d, "x_num": x.numerator, "x_den": x.denominator, "U_den": 1 << k,
           "types": [[K, list(A)] for K, A in S['types']], "U_num": Unum, "root_types": root}
    fn = f'../../results/window-n-cert-d{d}.json.gz'
    json.dump(out, gzip.open(fn, 'wt')); print('wrote', fn)
