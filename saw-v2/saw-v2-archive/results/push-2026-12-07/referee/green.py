#!/usr/bin/env python3
"""Referee C(i): SRW critical Green function C(x) = d*int_0^inf prod_i e^{-u} I_{x_i}(u) du
on Z^d for all |x|_1 <= N, via exp-sinh double-exponential quadrature on mpmath Bessel values.
Usage: green.py d N h_inv out.json"""
import sys, json, itertools
import mpmath
mpmath.mp.dps = 34
d, N, hinv, out = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]

def keys(d, N):
    ks = set()
    def rec(prefix, maxv, rem):
        if len(prefix) == d:
            ks.add(tuple(prefix)); return
        for v in range(min(maxv, rem), -1, -1):
            rec(prefix + [v], v, rem - v)
    rec([], N, N)
    return sorted(ks)

def compute(hinv):
    h = mpmath.mpf(1) / hinv
    T = mpmath.mpf('4.6')
    M = int(T * hinv)
    nodes = []
    for j in range(-M, M + 1):
        t = j * h
        u = mpmath.exp(mpmath.pi / 2 * mpmath.sinh(t))
        wt = h * mpmath.pi / 2 * mpmath.cosh(t) * u
        eu = mpmath.exp(-u)
        f = [mpmath.besseli(n, u) * eu for n in range(N + 1)]
        nodes.append((wt, f))
    C = {}
    for key in keys(d, N):
        s = mpmath.mpf(0)
        for wt, f in nodes:
            pr = wt
            for xi in key:
                pr *= f[xi]
            s += pr
        C[key] = d * s
    return C

C1 = compute(hinv)
C2 = compute(2 * hinv)
err = max(abs(C1[k] - C2[k]) / C2[k] for k in C2)
print('d', d, 'N', N, 'keys', len(C2), 'max rel diff h vs h/2:', mpmath.nstr(err, 3))
print('C(0) =', mpmath.nstr(C2[(0,) * d], 25), ' return prob', mpmath.nstr(1 - 1 / C2[(0,) * d], 15))
# harmonicity check: C(x) - (1/2d) sum_e C(x+e) = delta_{x0}
def key(v): return tuple(sorted((abs(a) for a in v), reverse=True))
worst = 0
for kk in C2:
    if sum(kk) > N - 1: continue
    x = list(kk)
    s = mpmath.mpf(0)
    for i in range(d):
        for sg in (1, -1):
            y = x[:]; y[i] += sg
            s += C2[key(y)]
    r = C2[kk] - s / (2 * d) - (1 if sum(kk) == 0 else 0)
    worst = max(worst, abs(r))
print('max |harmonicity residual| over |x|_1 <=', N - 1, ':', mpmath.nstr(worst, 3))
json.dump({'d': d, 'N': N, 'C': {','.join(map(str, k)): mpmath.nstr(v, 30) for k, v in C2.items()},
           'quad_rel_err': mpmath.nstr(err, 3), 'harm_resid': mpmath.nstr(worst, 3)}, open(out, 'w'))
