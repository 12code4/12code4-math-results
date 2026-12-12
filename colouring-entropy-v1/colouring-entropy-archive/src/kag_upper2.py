"""Second, independent kagome program (numpy, no shared code with kag_cyl.c).

v is stored as an array of shape (q,)*P, axis j = colour of line j (P = 2p lines, cyclic).
t[(a,a'),(b,b')] = [a!=b][a'!=b'] (q - |{a,a',b,b'}|) is built as a (q,q,q,q) array and applied
with np.tensordot to the axis pairs (1,2),(3,4),...,(P-1,0) [T_1] and then (0,1),(2,3),... [T_0].
Power iteration, then Collatz-Wielandt ratios on the final vector.
Rounding: tensordot is a nonnegative sum of q^2 products per entry (any order, FMA or not),
so each block step is within (1 +- u)^(q^2) componentwise; E = 2p q^2 block roundings in all,
plus 1 for the ratio. Output: q p iters %a(min) %a(max) %a(min v) E seconds
"""
import sys, time
import numpy as np

q, p = int(sys.argv[1]), int(sys.argv[2])
iters = int(sys.argv[3]) if len(sys.argv) > 3 else 40
P = 2 * p
t = np.zeros((q, q, q, q))
for a in range(q):
    for a2 in range(q):
        for b in range(q):
            for b2 in range(q):
                if a != b and a2 != b2:
                    t[b, b2, a, a2] = q - len({a, a2, b, b2})  # out axes first, in axes last

def apply_pair(v, i, j):
    # contract axes i, j of v with t's input axes; result's new axes go to the front -> move back
    w = np.tensordot(t, v, axes=([2, 3], [i, j]))
    # w axes: (out_i, out_j, remaining axes of v in order)
    rest = [k for k in range(P) if k not in (i, j)]
    order = [None] * P
    order[i], order[j] = 0, 1
    for n, k in enumerate(rest):
        order[k] = n + 2
    return np.transpose(w, order).copy()

def applyM(v):
    for j in range(1, P, 2):
        v = apply_pair(v, j, (j + 1) % P)
    for j in range(0, P, 2):
        v = apply_pair(v, j, j + 1)
    return v

t0 = time.time()
v = np.ones((q,) * P)
for it in range(1, iters + 1):
    u = applyM(v)
    r = u / v
    mn, mx = r.min(), r.max()
    v = u / u.max()
    print('it', it, mn, mx, mx / mn - 1, file=sys.stderr, flush=True)
    if mx / mn - 1 < 1e-14:
        break
u = applyM(v)
r = u / v
assert np.isfinite(r).all() and v.min() > 0
E = 2 * p * q * q
print(q, p, it, float(r.min()).hex(), float(r.max()).hex(), float(v.min()).hex(), E, '%.1f' % (time.time() - t0))
