"""Build an N1 certificate (lead's JSON format) from my own float fixed point, to exercise
verify_cert1.py and as an independent bound.  Usage: mkcert1.py d inv_x out [rel_offset]
U is the Newton fixed point at x' = x*(1+rel_offset) (default 5e-7), rounded up to /2^60."""
import sys, gzip, json, math
import numpy as np
from fractions import Fraction
from n1gram import N1, Structure
from growth1 import newton

d = int(sys.argv[1]); inv = Fraction(sys.argv[2]); out = sys.argv[3]
off = float(sys.argv[4]) if len(sys.argv) > 4 else 5e-7
x = 1 / inv
St = Structure(N1(d))
xf = float(x)
ok, U, it = newton(St, xf * 0.99, np.zeros(St.nt)); assert ok
ok, U, it = newton(St, xf, U); assert ok, "x not below x_c"
xu = xf * (1 + off)
ok, U, it = newton(St, xu, U); assert ok, "x' not below x_c"
Den = 2 ** 60
Un = [int(math.ceil(u * Den)) for u in U]
C = dict(d=d, x_num=x.numerator, x_den=x.denominator, U_den=Den,
         types=[[T[0], list(T[1])] for T in St.order], U_num=Un, root_types=St.roots,
         grammar='N1 (checker self-test)')
with gzip.open(out, 'wt') as f:
    json.dump(C, f)
print(f"wrote {out}: d={d} x=1/{float(inv)}, U from fixed point at x'=x(1+{off})")
