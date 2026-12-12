#!/usr/bin/env python3
"""check_dump.py -- exact (Python int / fractions.Fraction) Collatz-Wielandt check of a matrix
dumped by auto_c (restricted to the reachable set R, root = index 0).

Checks: x_i >= 1; every column index < |R| (R closed); computes rho_cert = max_i (Mx)_i / x_i as
a Fraction; for each claimed p/q checks (Mx)_i * q <= p * x_i for every i; computes the walk
counts a_n = e_0^T M^n 1 for n <= NMAX (exact ints) for comparison with c_n.
Usage: check_dump.py dumpfile NMAX [p/q ...]
"""
import sys
from fractions import Fraction
import numpy as np

f = open(sys.argv[1], 'rb')
nr, ne = np.frombuffer(f.read(16), dtype=np.uint64)
nr, ne = int(nr), int(ne)
x = np.frombuffer(f.read(8 * nr), dtype=np.uint64)
ptr = np.frombuffer(f.read(8 * (nr + 1)), dtype=np.uint64).astype(np.int64)
col = np.frombuffer(f.read(4 * ne), dtype=np.uint32).astype(np.int64)
mul = np.frombuffer(f.read(ne), dtype=np.uint8).astype(np.int64)
assert f.read() == b'', "trailing bytes"
assert ptr[0] == 0 and ptr[-1] == ne and np.all(np.diff(ptr) >= 0)
assert int(col.max()) < nr, "R not closed"
assert int(x.min()) >= 1, "x not positive"
assert int(x.max()) < 2**58
# (Mx)_i exactly: products mul*x < 2^63, row sums: check bound first
assert int(mul.max()) * int(x.max()) * int(np.diff(ptr).max()) < 2**63
xi = x.astype(np.int64)
acc = np.zeros(nr, dtype=np.int64)
nz = np.diff(ptr) > 0
acc[nz] = np.add.reduceat(mul * xi[col], ptr[:-1][nz])
# exact max ratio: float prefilter, then exact Fraction over all rows within 1e-9 of the float max
assert int(acc.max()) < 2**53 and int(xi.max()) < 2**53  # float prefilter exactness
rf = acc.astype(np.float64) / xi.astype(np.float64)
top = float(rf.max())
cand = np.nonzero(rf >= top * (1 - 1e-9))[0]
best = max(Fraction(int(acc[i]), int(xi[i])) for i in cand)
# sanity of the prefilter: every other row has float ratio < top(1-1e-9), and float error is
# < 1e-15 relative, so no row outside cand can exceed best.
print("states %d entries %d; exact max (Mx)_i/x_i = %d/%d = %.12f (candidates %d)" % (nr, ne, best.numerator, best.denominator, float(best), len(cand)))
for c in sys.argv[3:]:
    p, q = map(int, c.split('/'))
    # exact row-by-row: acc_i * q <= p * x_i   (Python ints)
    A = acc.tolist(); X = xi.tolist()
    bad = sum(1 for a_, x_ in zip(A, X) if a_ * q > p * x_)
    print("claim %s: exact rows violating (Mx)_i q <= p x_i: %d -> %s" % (c, bad, "HOLDS" if bad == 0 else "FAILS with this x"))
# walk counts, exact in int64 (asserted to stay below 2^58 before each step)
nmax = int(sys.argv[2])
v = np.ones(nr, dtype=np.int64)
out = []
for n in range(nmax):
    assert int(v.max()) * int(mul.max()) * int(np.diff(ptr).max()) < 2**63
    w = np.zeros(nr, dtype=np.int64)
    w[nz] = np.add.reduceat(mul * v[col], ptr[:-1][nz])
    v = w; out.append(int(v[0]))
print("a_n(final, from dump):", *out)
