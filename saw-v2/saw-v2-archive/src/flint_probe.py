"""Probe the python-flint API available in the Actions venv (used by z3_certify.py)."""
import time
import flint
from flint import arb, acb, arb_mat, ctx
print('python-flint', flint.__version__)
ctx.prec = 100
for name in ['bessel_i', 'integral']:
    print(name, getattr(acb, name).__doc__)
print('arb_mat.solve', arb_mat.solve.__doc__)
z = acb(2.5)
for call in ['z.bessel_i(3)', 'z.bessel_i(3, scaled=True)', 'acb.bessel_i(z, 3)']:
    try:
        print(call, eval(call))
    except Exception as e:
        print(call, 'ERR', e)
print('gamma', arb(1) / 24, (arb(1) / 24).gamma())
f = lambda v, analytic: v.exp() * ((v.exp()).bessel_i(0, scaled=True)) ** 3
t = time.time()
I = acb.integral(f, 0, 23, rel_tol=arb(2) ** -70)
print('int', I, time.time() - t)
import random
n = 42
A = arb_mat([[arb(random.random() + (5 if i == j else 0)) for j in range(n)] for i in range(n)])
B = arb_mat([[arb(random.random()) for j in range(6)] for i in range(n)])
t = time.time()
for _ in range(20):
    X = A.solve(B)
print('solve42', (time.time() - t) / 20, X[0, 0])
a = arb(1.234, 1e-20)
print('mid/rad', a.mid(), a.rad(), float(a.mid()), float(a.rad()), a.upper() if hasattr(a, 'upper') else 'no upper')
print('union', arb(1).union(arb(2)), 'float', float(arb(1) / 3), 'lower', (arb(1) / 3).lower())
