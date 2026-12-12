"""Numerical critical point, exact certificate, series check for the second-implementation grammar."""
import sys, time, json, argparse
from fractions import Fraction
import numpy as np
sys.path.insert(0, __import__('os').path.dirname(__file__))
from hexgram import Grammar, closure, compile_system

ap = argparse.ArgumentParser()
ap.add_argument('--R', type=int, default=2)
ap.add_argument('--bound', default='5.6859')
ap.add_argument('--nseries', type=int, default=12)
args = ap.parse_args()
t0 = time.time()
G = Grammar(args.R)
types, _ = closure(G, verbose=False)
var, polys, root = compile_system(G, types)
nv = len(var)
nmon = sum(len(p) for p in polys)
print(f"R={args.R}: types={len(types)} variables={nv} monomials={nmon} rootmonomials={len(root)} "
      f"maxdeg={max(len(m) for p in polys for m in p)} (build {time.time()-t0:.2f}s)", flush=True)

# vectorised evaluation
mons = [(i, m, c) for i, p in enumerate(polys) for m, c in p.items()]
maxd = max(len(m) for _, m, _ in mons)
rows = np.array([i for i, _, _ in mons]); coef = np.array([c for _, _, c in mons], float)
cols = np.full((len(mons), maxd), nv)  # index nv = constant 1
for k, (_, m, _) in enumerate(mons):
    cols[k, :len(m)] = m

def F(y):
    ye = np.append(y, 1.0)
    v = coef * np.prod(ye[cols], axis=1)
    return np.bincount(rows, v, minlength=nv)

def J(y):
    ye = np.append(y, 1.0)
    Jm = np.zeros((nv, nv))
    for k in range(len(mons)):
        m = cols[k]
        for a in range(maxd):
            if m[a] == nv: continue
            pr = coef[k]
            for b in range(maxd):
                if b != a: pr *= ye[m[b]]
            Jm[rows[k], m[a]] += pr
    return Jm

def lfp(x, tol=1e-15, maxit=200):
    """Newton from 0 (monotone for x < x_c); returns (y, rho) or None if no LFP."""
    y = np.zeros(nv)
    for _ in range(maxit):
        Jm = x * J(y)
        r = x * F(y) - y
        try:
            dy = np.linalg.solve(np.eye(nv) - Jm, r)
        except np.linalg.LinAlgError:
            return None
        if not np.all(np.isfinite(dy)) or np.any(dy < -1e-9 * (1 + np.abs(y))) or y.max() > 1e12:
            return None
        y = y + dy
        if np.max(np.abs(dy) / (1 + np.abs(y))) < tol:
            break
    else:
        return None
    rho = max(abs(np.linalg.eigvals(x * J(y))))
    if rho >= 1 or np.max(np.abs(x * F(y) - y) / (1 + y)) > 1e-10:
        return None
    return y, rho

# bisection on x
lo, hi = 0.0, 1.0 / 3.0
while lfp(hi) is not None:
    hi *= 1.5
for _ in range(80):
    mid = (lo + hi) / 2
    if lfp(mid) is not None:
        lo = mid
    else:
        hi = mid
xc = lo
res = None; dl = 1e-12
while res is None:
    res = lfp(lo * (1 - dl)); dl *= 10
y, rho = res; print(f"  (LFP found at x_c*(1-{dl/10:.0e}))")
print(f"critical x_c ~ {xc:.15g}, growth 1/x_c ~ {1/xc:.12f}; rho(x J) just below x_c = {rho:.6f}", flush=True)

# ---------------- exact certificate -----------------
B = Fraction(args.bound)
x0 = 1 / B
if float(x0) >= xc:
    print(f"bound {B} is below the critical value: no certificate possible")
    sys.exit(0)
x1 = (float(x0) + xc) / 2
y1, rho1 = lfp(x1)
yq = [Fraction(float(v) * (1 + 1e-12)).limit_denominator(10**18) + Fraction(1, 10**18) for v in y1]
t1 = time.time()
ok = True; worst = Fraction(0)
for i, p in enumerate(polys):
    s = Fraction(0)
    for m, c in p.items():
        pr = Fraction(c)
        for j in m:
            pr *= yq[j]
        s += pr
    lhs = x0 * s
    if lhs > yq[i]:
        ok = False
    worst = max(worst, lhs / yq[i])
print(f"EXACT certificate at 1/x0 = {B}: x0*F(y) <= y for all {nv} vars: {ok}; "
      f"max ratio x0*F(y)_i/y_i = {float(worst):.9f} (exact check {time.time()-t1:.2f}s); all y_i>0: {all(v>0 for v in yq)}")
cert = {'R': args.R, 'bound': str(B), 'variables': [[int(t), int(o)] for t, o in var],
        'y': [[v.numerator, v.denominator] for v in yq], 'ok': ok}
json.dump(cert, open(f'cert_R{args.R}.json', 'w'))
# root finite?
rs = sum(Fraction(c) * np.prod([yq[j] for j in m]) if m else Fraction(c) for m, c in root.items())
print(f"root series bound at x0: x0*G(y) <= {float(x0*rs):.6g} (finite)")

# ---------------- power series coefficients -----------------
N = args.nseries
S = np.zeros((nv, N + 1), dtype=object)
for i in range(nv):
    for k in range(N + 1): S[i, k] = 0
def mulser(a, b):
    c = [0] * (N + 1)
    for i, ai in enumerate(a):
        if ai:
            for j in range(N + 1 - i):
                c[i + j] += ai * b[j]
    return c
for it in range(N):
    new = []
    for i, p in enumerate(polys):
        acc = [0] * (N + 1)
        for m, c in p.items():
            s = [0] * (N + 1); s[0] = c
            for j in m: s = mulser(s, list(S[j]))
            acc = [u + v for u, v in zip(acc, s)]
        new.append([0] + acc[:N])
    for i in range(nv): S[i] = new[i]
acc = [0] * (N + 1)
for m, c in root.items():
    s = [0] * (N + 1); s[0] = c
    for j in m: s = mulser(s, list(S[j]))
    acc = [u + v for u, v in zip(acc, s)]
rootser = [0] + acc[:N]
A = [None, 1, 3, 11, 44, 186, 814, 3652, 16689, 77359, 362671, 1716033, 8182213]
print("n  grammar[x^n]  n*A(n)  ratio")
for n in range(1, N + 1):
    print(n, rootser[n], n * A[n], f"{rootser[n]/(n*A[n]):.4f}", "OK" if rootser[n] >= n * A[n] else "FAIL")
print(f"total {time.time()-t0:.1f}s")
