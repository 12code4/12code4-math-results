"""Build a test certificate in the lead's JSON format from my own float fixed point
(used to exercise verify_cert.py, and as an independent bound)."""
import sys, gzip, json, math
import numpy as np
from fractions import Fraction
from growth import build, newton

d = int(sys.argv[1]); inv = Fraction(sys.argv[2]); out = sys.argv[3]
x = 1 / inv
B = build(d); dag = B['dag']; order = B['order']; nt = len(order)
xf = float(x)
# fixed point at a point between x and x_c: scan upward until Newton fails
lo = xf; U = np.zeros(nt); ok, U, J, it = newton(dag, xf, U, nt); assert ok
if len(sys.argv) > 4:   # given x' directly (relative offset)
    xm = xuse = xf * (1 + float(sys.argv[4]))
    ok, Uuse, J, it = newton(dag, xuse, U, nt); assert ok
else:
    step = xf * 1e-7
    xm, Um = xf, U
    for k in range(1, 200):
        ok, U2, J, it = newton(dag, xf + k * step, Um, nt)
        if not ok:
            break
        xm, Um = xf + k * step, U2
    xuse = 0.5 * (xf + xm)
    ok, Uuse, J, it = newton(dag, xuse, Um * 0.999, nt); assert ok
Den = 2 ** 60
Un = [int(math.ceil(u * Den)) for u in Uuse]
C = dict(d=d, x_num=x.numerator, x_den=x.denominator, U_den=Den,
         types=[[T[0], list(T[1])] for T in order], U_num=Un, root_types=B['roots'])
with gzip.open(out, 'wt') as f:
    json.dump(C, f)
print(f"wrote {out}: x=1/{float(inv)}, U from fixed point at x'={xuse:.12f} (last Newton-ok x {xm:.12f})")
