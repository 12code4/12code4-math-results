"""Second check of the LOC_3 tail constants (rowsG3.tex, Proposition r3:LOC3tail) at c = 1/2.
Written from the statement in the paper; exact rationals (sympy Rational / Python Fraction) only.
Checks (T1), (T2), (R2_b) b=1..B2, (R1a), (R1b) at N = 5277 with (r,K) = (113/100, 17), recomputes
B1, B2, H, max D_b, and reports, for each condition, the least N from which it holds (scan of N).
usage: python3 loc3_tail_second.py
"""
from fractions import Fraction as F
from math import comb
import sympy as sp

c = F(1, 2)
r = F(113, 100)
K = 17
N = 5277
q = K * K // 4

def least_pow(target):
    B, p = 0, F(1)
    while not p > target:
        B += 1; p *= r
    return B

B1 = least_pow(2 / c)
B2 = least_pow(1 / c)
H = 1 + B1 * (K - 1)
Db = {b: 1 + B1 * (K - 1) + comb(b * (K - 1) + 1, 2) for b in range(0, B2 + 1)}
print(f"B1={B1} B2={B2} H={H} maxDb={max(Db[b] for b in range(1, B2+1))}  (paper: 12, 6, 193, 4849)")

n = sp.symbols('n')
cS, rS = sp.Rational(c.numerator, c.denominator), sp.Rational(r.numerator, r.denominator)

def quad_ok(expr, N0, name):
    P = sp.Poly(sp.expand(expr), n)
    co = P.all_coeffs()
    assert P.degree() == 2, (name, P.degree())
    a2, a1, a0 = co
    vertex = -a1 / (2 * a2)
    val = P.eval(N0)
    ok = (a2 > 0) and (vertex <= N0) and (val >= 0)
    print(f"  {name}: lead={a2} (>0: {a2>0}), vertex={float(vertex):.3f} (<= {N0}: {vertex<=N0}), value at N={float(val):.6g} (>=0: {val>=0}) -> {'OK' if ok else 'FAIL'}")
    return ok, P

allok = True
def check_at(N0, verbose=False):
    """returns dict cond -> bool at N0 (exact)"""
    res = {}
    res['T1a'] = r ** B1 >= (2 / c) * (1 + F(1, N0))
    res['T1b'] = r ** B2 >= (1 + F(3, N0)) / c
    t0 = cS * n / 2 - 1
    phi = K**2 * t0**2 - (2*n - 1) * (K*t0 + K*(K-1) + 2*t0*q*(rS - 1))
    Pp = sp.Poly(sp.expand(phi), n); a2, a1, a0 = Pp.all_coeffs()
    res['T2'] = bool(a2 > 0 and -a1/(2*a2) <= N0 and Pp.eval(N0) >= 0)
    for b in range(1, B2 + 1):
        res[f'R2_{b}'] = 4 * c * r**(b-1) * N0 * N0 >= (N0 + Db[b] + 3) ** 2
    res['R1a'] = 4 * c * N0 * N0 >= (N0 + H + 2) ** 2
    t0N = c * N0 * N0 / (N0 + H - 1) - 1
    alpha = t0N / N0
    beta = (F(N0 + H - 1) * (N0 + H + 2)) / (2 * c * N0 * N0) - 1
    aS = sp.Rational(alpha.numerator, alpha.denominator); bS = sp.Rational(beta.numerator, beta.denominator)
    for Kp in (3, H - 1):
        Q = Kp**2 * aS**2 * n**2 - (n + Kp) * (Kp*aS*n + Kp*(Kp-1) + aS*n*Kp**2*bS/2)
        P = sp.Poly(sp.expand(Q), n); a2, a1, a0 = P.all_coeffs()
        res[f'R1b_K{Kp}'] = bool(a2 > 0 and -a1/(2*a2) <= N0 and P.eval(N0) >= 0)
        if verbose:
            print(f"  R1b K'={Kp}: alpha={float(alpha):.6f} beta={float(beta):.6f} lead={float(a2):.6g} vertex={float(-a1/(2*a2)):.2f} value={float(P.eval(N0)):.6g}")
    if verbose:
        print(f"  T2: lead={a2} ...")
    return res

print(f"\nConditions at N = {N}:")
res = check_at(N, verbose=True)
# print T2 detail
t0 = cS * n / 2 - 1
phi = sp.expand(K**2 * t0**2 - (2*n - 1) * (K*t0 + K*(K-1) + 2*t0*q*(rS - 1)))
quad_ok(phi, N, 'T2 phi(n)')
for b in range(1, B2 + 1):
    lhs = 4 * c * r**(b-1) * N * N; rhs = (N + Db[b] + 3) ** 2
    print(f"  R2_{b}: D_b={Db[b]}  4c r^(b-1) N^2 = {float(lhs):.6g} >= (N+D_b+3)^2 = {rhs}: {lhs >= rhs}")
for k_, v in res.items():
    print(f"  {k_}: {v}")
print("ALL CONDITIONS HOLD AT N =", N, ":", all(res.values()))

# least N for each condition (each is upward closed by the proposition's argument); scan downward
print("\nLeast N (scan) from which each condition holds, scanning N in [500, 5277]:")
names = list(res.keys())
last_fail = {k_: None for k_ in names}
for N0 in range(N, 499, -1):
    rr = check_at(N0)
    for k_ in names:
        if not rr[k_] and last_fail[k_] is None:
            last_fail[k_] = N0
    if all(v is not None for v in last_fail.values()):
        break
for k_ in names:
    print(f"  {k_}: last failure {last_fail[k_]}, holds from {last_fail[k_]+1 if last_fail[k_] else '<=500'}")
