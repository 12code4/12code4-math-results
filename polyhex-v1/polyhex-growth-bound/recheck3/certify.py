"""recheck3: critical point, rational certificate, exact verification.

usage: python3 certify.py system.txt
"""
import sys, time
from fractions import Fraction
import numpy as np
from system import load, series

t0 = time.time()
nvar, eqs = load(sys.argv[1])

# flat monomial list for numpy
LHS, COEF, VARS = [], [], []
for v, eq in enumerate(eqs):
    for c, rest in eq:
        LHS.append(v); COEF.append(c); VARS.append(rest)
LHS = np.array(LHS); COEF = np.array(COEF, dtype=float)
MAXD = max(len(r) for r in VARS)

def F_J(y):
    """F(y) and Jacobian dF/dy (float)."""
    Fv = np.zeros(nvar); J = np.zeros((nvar, nvar))
    for m, rest in enumerate(VARS):
        vals = [y[u] for u in rest]
        p = COEF[m] * np.prod(vals) if vals else COEF[m]
        Fv[LHS[m]] += p
        for j, u in enumerate(rest):
            q = COEF[m]
            for i2, w in enumerate(rest):
                if i2 != j: q *= y[w]
            J[LHS[m], u] += q
    return Fv, J

def solve(x, iters=400):
    """least fixed point of y = x F(y) by Newton from 0; None if it fails."""
    y = np.zeros(nvar)
    for _ in range(iters):
        Fv, J = F_J(y)
        G = y - x * Fv
        try:
            dy = np.linalg.solve(np.eye(nvar) - x * J, -G)
        except np.linalg.LinAlgError:
            return None, None
        y = y + dy
        if not np.all(np.isfinite(y)) or np.any(y < -1e-12) or y.max() > 1e8:
            return None, None
        if np.max(np.abs(dy)) < 1e-15 * max(1.0, y.max()):
            break
    Fv, J = F_J(y)
    rho = max(abs(np.linalg.eigvals(x * J)))
    if np.max(np.abs(y - x * Fv)) > 1e-11 * y.max() or rho >= 1:
        return None, None
    return y, rho

# --- critical point by bisection on feasibility (fixed point exists with rho(xJ) < 1)
lo, hi = 1 / 5.70, 1 / 5.67
assert solve(lo)[0] is not None and solve(hi)[0] is None
for _ in range(48):
    mid = (lo + hi) / 2
    if solve(mid)[0] is not None: lo = mid
    else: hi = mid
xc = lo
print(f"critical x_c ~ {xc:.12f}  growth 1/x_c ~ {1/xc:.9f}   ({time.time()-t0:.1f}s)")

# --- certificate
x0 = Fraction(10000, 56859)
x1 = 1 / 5.68588                      # between x0 and x_c
y1, rho1 = solve(x1)
print(f"x1 = 1/5.68588: rho(x1 J) = {rho1:.6f}, y range [{y1.min():.4g}, {y1.max():.4g}], y_root = {y1[0]:.6f}")

def exact_check(yq, label):
    """exact test x0*F(y) <= y componentwise, y a list of Fractions > 0."""
    assert all(q > 0 for q in yq)
    Fq = [Fraction(0)] * nvar
    for v, eq in enumerate(eqs):
        s = Fraction(0)
        for c, rest in eq:
            p = Fraction(c)
            for u in rest: p *= yq[u]
            s += p
        Fq[v] = s
    slack = [1 - x0 * Fq[v] / yq[v] for v in range(nvar)]
    ok = all(s >= 0 for s in slack)
    mn = min(slack)
    print(f"[{label}] exact check: {'PASS' if ok else 'FAIL'}; min relative slack 1 - x0 F_v(y)/y_v = {float(mn):.3e} (var {slack.index(mn)})")
    return ok, mn

def integer_check(a, Q):
    """same test, y_v = a_v / Q, in pure integers: 10000*sum c prod a * Q^(D-deg) <= 56859 * a_v * Q^(D-1)."""
    D = MAXD
    for v, eq in enumerate(eqs):
        lhs = 0
        for c, rest in eq:
            p = c
            for u in rest: p *= a[u]
            lhs += p * Q ** (D - len(rest))
        if 10000 * lhs > 56859 * a[v] * Q ** (D - 1):
            return False
    return True

# fine certificate: denominators 10^12
Q = 10 ** 12
a = [int(round(float(t) * Q)) for t in y1]
yq = [Fraction(ai, Q) for ai in a]
ok, _ = exact_check(yq, "y1 rounded to denominator 10^12")
print("  pure-integer recheck:", integer_check(a, Q))
with open('certificate.txt', 'w') as f:
    f.write(f"# x0 = 10000/56859 ; y_v = a_v / 10^12 ; variable order as in system.txt (type-major)\n")
    for v, ai in enumerate(a): f.write(f"{v} {ai}\n")

# coarse versions
for Qc in (10 ** 6, 10 ** 5, 10 ** 4):
    ac = [max(1, int(round(float(t) * Qc))) for t in y1]
    exact_check([Fraction(t, Qc) for t in ac], f"y1 rounded to denominator {Qc}")
for sig in (6, 5, 4):
    yc = [Fraction(float(f"{t:.{sig-1}e}")).limit_denominator(10 ** 15) for t in y1]
    yc = [Fraction(int(round(float(t) * 10 ** (sig - 1 - int(np.floor(np.log10(float(t))))))), 10 ** (sig - 1 - int(np.floor(np.log10(float(t)))))) for t in y1]
    exact_check(yc, f"y1 rounded to {sig} significant digits")

# certificate at a different x1 (closer to x_c) for robustness
y2, _ = solve(1 / 5.68587300)
ok2, _ = exact_check([Fraction(int(round(t * 10 ** 12)), 10 ** 12) for t in y2], "y from x=1/5.685873, denominator 10^12")

print("root series to n=10:", series(nvar, eqs, 10)[0][1:])
print(f"total {time.time()-t0:.1f}s")
