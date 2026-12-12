"""Second program for honeycomb q-colourings (numpy einsum; written separately from hcq_cyl.c).

(T v)(x) = sum_y prod_k t(x_k, y_k, y_{k+1}) v(y), t(a,b,c) = q - |{a,b,c}|, y_n = y_0.
For each c = y_0: A = v[c]; A <- t[x0, c, y1] A; then for k = 1..n-1 sum out y_k against
t[x_k, y_k, y_{k+1}] (y_n = c) with np.einsum on a (q^k, q, q, rest) reshape; u += A.
Rounding: per stage a nonnegative sum of q products (any order), q-1 additions over c:
E = n q + q + 1 (generous). Output: q n iters %a(min) %a(max) %a(min v) E seconds
"""
import sys, time
import numpy as np

q, n = int(sys.argv[1]), int(sys.argv[2])
iters = int(sys.argv[3]) if len(sys.argv) > 3 else 400
t = np.zeros((q, q, q))
for a in range(q):
    for b in range(q):
        for c in range(q):
            t[a, b, c] = q - len({a, b, c})

def Tv(v):
    u = np.zeros(q ** n)
    for c in range(q):
        A = v[c * q ** (n - 1):(c + 1) * q ** (n - 1)]          # axes y_1..y_{n-1}
        if n == 1:
            u += (t[:, c, c] * v[c])
            continue
        A = A.reshape(q, -1)                                    # (y_1, rest)
        A = (t[:, c, :][:, :, None] * A[None, :, :]).reshape(-1)  # (x_0, y_1, rest)
        for k in range(1, n):
            P = q ** k
            if k < n - 1:
                A = np.einsum('xyz,pyzr->pxzr', t, A.reshape(P, q, q, -1)).reshape(-1)
            else:
                A = np.einsum('xy,py->px', t[:, :, c], A.reshape(P, q)).reshape(-1)
        u += A
    return u

t0 = time.time()
v = np.ones(q ** n)
for it in range(1, iters + 1):
    u = Tv(v)
    r = u / v
    mn, mx = r.min(), r.max()
    v = u / u.max()
    print('it', it, mn, mx, mx / mn - 1, file=sys.stderr, flush=True)
    if mx / mn - 1 < 1e-14:
        break
u = Tv(v); r = u / v
assert v.min() > 0 and np.isfinite(r).all()
print(q, n, it, float(r.min()).hex(), float(r.max()).hex(), float(v.min()).hex(), n * q + q + 1, '%.1f' % (time.time() - t0))
