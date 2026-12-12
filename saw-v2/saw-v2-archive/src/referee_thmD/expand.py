"""Referee: exact 1/q expansion of the Perron pair of M(q) = qF + G and the
uniform sign check, with Python big integers (object arrays) -- no overflow.

tM = F + tG, t = 1/q.  Seek mu(t) = sum m_j t^j, x(t) = sum x_j t^j with
  F x_j + G x_{j-1} = sum_{i=0..j} m_i x_{j-i},  m_0 = 1, x_0 = 1, x_j(s*) = 0 (j>=1),
s* = the unique fixed point of the fresh map f.  Then (I-F)x_j = r_j solvable iff r_j(s*) = 0,
which fixes m_j = (G x_{j-1})(s*) - sum_{i=1}^{j-1} m_i x_{j-i}(s*) = (G x_{j-1})(s*).
Eigenvalue of M: lambda(q) = q*mu = q + m_1 + m_2/q + ...
"""
import sys, time
from fractions import Fraction as Fr
import numpy as np
from auto import build

def setup(k):
    st, u, f, r, c = build(k)
    n = len(st)
    f = np.array(f, dtype=np.int64); u = np.array(u, dtype=object)
    assert (f >= 0).all()
    r = np.array(r, dtype=np.int64); c = np.array(c, dtype=np.int64)
    return st, n, f, u, r, c

def Gmul(x, n, f, u, r, c):
    # G = (used-axis edges) - 2u * [fresh edge]
    y = np.zeros(n, dtype=object)
    np.add.at(y, r, x[c])
    y = y - 2 * u * x[f]
    return y

def solve_IminusF(rhs, f, star, order):
    # y(s) - y(f(s)) = rhs(s), y(star)=0; process states in order of depth
    y = np.zeros(len(f), dtype=object)
    for s in order:            # order: increasing depth, star first
        if s != star:
            y[s] = rhs[s] + y[f[s]]
    return y

def depth_order(f, star):
    n = len(f)
    depth = np.full(n, -1); depth[star] = 0
    # iterate: depth[s] = depth[f[s]]+1
    changed = True; it = 0
    while (depth < 0).any():
        m = (depth < 0) & (depth[f] >= 0)
        if not m.any():
            raise RuntimeError("states not reaching star")
        depth[m] = depth[f[m]] + 1; it += 1
    return np.argsort(depth, kind='stable'), depth.max()

def expansion(k, J, data=None):
    st, n, f, u, r, c = data or setup(k)
    fixed = [s for s in range(n) if f[s] == s]
    assert len(fixed) == 1, fixed
    star = fixed[0]
    order, maxdepth = depth_order(f, star)
    xs = [np.ones(n, dtype=object)]
    ms = [1]
    for j in range(1, J + 1):
        Gx = Gmul(xs[j - 1], n, f, u, r, c)
        mj = Gx[star] - sum(ms[i] * xs[j - i][star] for i in range(1, j))
        ms.append(mj)
        rhs = Gx - sum((ms[i] * xs[j - i] for i in range(1, j + 1)), np.zeros(n, dtype=object))
        assert rhs[star] == 0
        xs.append(solve_IminusF(rhs, f, star, order))
    return dict(states=st, star=star, maxdepth=maxdepth, ms=ms, xs=xs, n=n, f=f, u=u, r=r, c=c)

def polymul_check(E, J, delta, t0):
    """x = sum_{j<=J+1} x_j t^j ; tLam = sum_{j<=J+1} m_j t^j + delta t^{J+1}.
    P(t) = (F + tG)x - tLam x, componentwise polynomial. Check coefficients < J+1 vanish,
    coefficient J+1 == -delta, then sufficient condition on (0,t0]."""
    n, f, u, r, c = E['n'], E['f'], E['u'], E['r'], E['c']
    xs = E['xs'][:J + 2]; ms = list(E['ms'][:J + 2]); ms[J + 1] += delta
    D = J + 1
    # coefficients of (F + tG) x: deg D+1
    P = [np.zeros(n, dtype=object) for _ in range(2 * D + 2)]
    for j in range(D + 1):
        P[j] = P[j] + xs[j][f]
        P[j + 1] = P[j + 1] + Gmul(xs[j], n, f, u, r, c)
    for i in range(D + 1):
        for j in range(D + 1):
            if ms[i]:
                P[i + j] = P[i + j] - ms[i] * xs[j]
    for j in range(D):
        assert all(v == 0 for v in P[j]), j
    assert all(v == -delta for v in P[D])
    # sufficient: -delta + sum_{i>D} max(P_i,0) t0^{i-D} <= 0 for every state
    worst = Fr(-10**30); worst_s = None
    bound = np.full(n, Fr(-delta), dtype=object)
    for i in range(D + 1, len(P)):
        pos = np.where(np.array([v > 0 for v in P[i]]), P[i], 0)
        bound = bound + pos * (t0 ** (i - D))
    mx = max(bound)
    # positivity of x: 1 + sum_j min(x_j,0) t0^j > 0
    lowx = np.ones(n, dtype=object) * Fr(1)
    for j in range(1, D + 1):
        neg = np.where(np.array([v < 0 for v in xs[j]]), xs[j], 0)
        lowx = lowx + neg * (t0 ** j)
    mnx = min(lowx)
    return mx, mnx, P

def threshold(E, J, delta, dmin=2, dmax=10**6):
    """smallest d0 (bisection on t0 = 1/(2 d0)) where the crude check passes."""
    lo, hi = dmin, dmax
    def ok(d):
        mx, mnx, _ = polymul_check(E, J, delta, Fr(1, 2 * d))
        return mx <= 0 and mnx > 0
    if not ok(hi): return None
    while lo < hi:
        mid = (lo + hi) // 2
        if ok(mid): hi = mid
        else: lo = mid + 1
    return lo

if __name__ == "__main__":
    k = int(sys.argv[1]); J = int(sys.argv[2])
    t = time.time()
    E = expansion(k, J + 1)
    print("k", k, "states", E['n'], "maxdepth", E['maxdepth'], "star", E['states'][E['star']])
    print("m_j (tLambda coefficients):", E['ms'])
    print("lambda = q", *[f"{m:+d}/q^{j-1}" for j, m in enumerate(E['ms']) if j >= 1])
    print("time", round(time.time() - t, 1))
