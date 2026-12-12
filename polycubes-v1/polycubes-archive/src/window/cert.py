"""Exact certificate for the window grammar at one dimension d.
A certificate is (x, U) with x rational and U[p] >= 0 rational per pair p = (state, C), such that
    Phi_x(U)[p] <= U[p] for every pair p          (exact rational check over the whole DAG),
where Phi_x is the right side of the grammar recursion.  Then every height-truncated generating function is <= U,
so the grammar's tree generating function converges at x and lambda_d <= 1/x.
Usage: python3 cert.py build d [kind]   (builds DAG, finds x, writes results/window-cert-d{d}{kind}.pkl.gz)
       python3 cert.py verify file"""
import sys, time, math, pickle, gzip
import numpy as np
from flint import fmpq, fmpz
from dag import build, arrays, iterate, rate

def fixed_point(x, layers, pr, NP, ND):
    T, it = iterate(x, layers, pr, NP, ND, itmax=200000, tol=1e-15)
    return T, it

def exact_check(B, x, U):
    """x: fmpq, U: list of fmpq.  Returns (ok, worst ratio float, n_fail)."""
    plist, dplist, terms, pr = B['plist'], B['dplist'], B['terms'], B['pair_root']
    ND = len(dplist)
    V = [fmpq(0)]*ND
    # process terms layer by layer, highest j first
    by = {}
    for (j, me, q, nx) in terms: by.setdefault(j, []).append((me, q, nx))
    for j in sorted(by, reverse=True):
        for me, q, nx in by[j]:
            V[me] += x*U[q]*(V[nx] if nx >= 0 else fmpq(1))
    ok = True; worst = 0.0; nfail = 0
    for p in range(len(plist)):
        r = pr[p]
        lhs = fmpq(1) if r < 0 else V[r]
        if r < 0:
            if U[p] < 1: ok = False; nfail += 1
            continue
        if lhs > U[p]: ok = False; nfail += 1
        if U[p] > 0: worst = max(worst, float(lhs/U[p]))
    return ok, worst, nfail

def make(d, kind='A'):
    t0 = time.time()
    B = build(d, kind)
    layers, pr = arrays(B); NP = len(B['plist']); ND = len(B['dplist'])
    lo, hi = rate(B, iters=34)
    print(f"x_c in [{lo:.10f},{hi:.10f}]  rate in [{1/hi:.6f},{1/lo:.6f}]", flush=True)
    for shrink in (2e-6, 1e-5, 1e-4):
        xp = lo*(1-shrink)
        T, it = fixed_point(xp, layers, pr, NP, ND)
        if T is None: continue
        xq = xp*(1-shrink)
        x = fmpq(math.floor(xq*10**12), 10**12)
        U = [fmpq(math.ceil(t*(1+1e-11)*10**15), 10**15) for t in T]
        ok, worst, nfail = exact_check(B, x, U)
        print(f"shrink {shrink}: iterations {it}, 1/x = {float(1/x):.6f}, exact check ok={ok} worst={worst:.12f} fails={nfail}", flush=True)
        if ok:
            bound = fmpq(math.ceil(float(1/x)*10**5)+1, 10**5)
            assert bound >= 1/x
            out = dict(d=d, kind=kind, x=str(x), U=[str(u) for u in U], bound=str(bound))
            fn = f"../../results/window-cert-d{d}{kind}.pkl.gz"
            pickle.dump(out, gzip.open(fn, 'wb'))
            print(f"d={d}: lambda_{d} <= {float(bound):.5f} (certificate {fn}, {time.time()-t0:.0f}s)")
            return
    print("no certificate")

if __name__ == '__main__':
    if sys.argv[1] == 'build':
        make(int(sys.argv[2]), sys.argv[3] if len(sys.argv) > 3 else 'A')
    else:
        c = pickle.load(gzip.open(sys.argv[2]))
        B = build(c['d'], c['kind'])
        x = fmpq(*map(int, c['x'].split('/'))) if '/' in c['x'] else fmpq(int(c['x']))
        U = [fmpq(*map(int, u.split('/'))) if '/' in u else fmpq(int(u)) for u in c['U']]
        ok, worst, nfail = exact_check(B, x, U)
        bnd = c['bound']; bq = fmpq(*map(int, bnd.split('/'))) if '/' in bnd else fmpq(int(bnd))
        print(f"d={c['d']} kind={c['kind']}: exact check ok={ok} fails={nfail} worst={worst:.12f}; bound {float(bq):.5f} >= 1/x: {bq >= 1/x}")
