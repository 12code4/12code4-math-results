"""c6_constraint.py -- claim C6: for all real 0 < s <= 1/4,  q(s) > 1  and
    D(s) := W q^(-mu) - (q - 1) >= 0   (in fact D(s) > 0).

Referee's own route (blind to src/uniform.py; no Sturm sequences, no log inequalities):
  (i)   q - 1 = s (1 + (7/2)s - 10 s^2); the bracket is a concave quadratic with values 1 at
        s = 0 and 5/4 at s = 1/4, so it is >= 1 on [0,1/4]  (by hand; re-checked exactly here).
  (ii)  small s, 0 < s <= s0 = 1/16.  D is analytic on |s| <= rho = 1/6 (exact margins:
        q, 1+qW, 1+2W+qW^2 stay in |w-1| < 1; the pole of m = 1/(2s)-1 is cancelled by W).
        Exact Taylor coefficients d_k (refcore.series_D): d_0=d_1=d_2=0, d_3=1/2, d_4=-2,
        d_5=3121/24.  Cauchy: |d_k| <= M rho^(-k), M >= max_{|s|=rho}|D| from acb balls on arcs.
        For 0 < s <= s0:
          D(s)/s^3 >= (d_3 - d_4^2/(4 d_5)) - sum_{k=6..N} |d_k| s0^(k-3)
                      - M rho^(-3) (s0/rho)^(N-2)/(1 - s0/rho)          =: LB   (exact, > 0).
        A sharper certified lower bound for min D/s^3 on (0,s0] is obtained by arb Horner
        evaluation of the Taylor polynomial on a subdivision.
  (iii) s0 <= s <= 1/4: real ball arithmetic (arb) with adaptive bisection on dyadic
        intervals; every leaf has a strictly positive lower bound for D.

Run:  python3 c6_constraint.py        (~5 s)
"""
import time
from flint import arb, acb, ctx
from refcore import Q, series_D, D_ball, upper_q, lower_q, analyticity_margins, fl
from c4_circle import max_on_circle_crude

ctx.prec = 128


def part_i():
    br = lambda s: 1 + Q(7, 2) * s - 10 * s * s
    assert br(Q(0)) == 1 and br(Q(1, 4)) == Q(5, 4)      # concave => >= 1 on [0,1/4]
    print('(i)   q - 1 = s(1 + 7s/2 - 10s^2), bracket concave, = 1 at 0 and 5/4 at 1/4: q > 1 on (0,1/4]')


def part_ii(N=70, rho=Q(1, 6), s0=Q(1, 16), K0=512):
    d = series_D(N + 1)                                   # d_0..d_N
    assert d[0] == d[1] == d[2] == 0 and d[3] == Q(1, 2) and d[4] == -2 and d[5] == Q(3121, 24)
    marg = analyticity_margins(rho)[:3]
    assert all(x < 1 for x in marg), marg
    M = max_on_circle_crude(D_ball, rho, K0)
    assert all(abs(d[k]) * rho ** k <= M for k in range(N + 1))      # sanity (Cauchy)
    ratio = s0 / rho
    tail = M * rho ** (-3) * ratio ** (N - 2) / (1 - ratio)
    quad_min = d[3] - d[4] ** 2 / (4 * d[5])              # min over R of d3 + d4 s + d5 s^2
    rest = sum(abs(d[k]) * s0 ** (k - 3) for k in range(6, N + 1))
    LB = quad_min - rest - tail
    print('(ii)  rho = %s: margins (|q-1|,|qW|,|2W+qW^2|) = %s;  M = max_{|s|=rho}|D| <= %.6f'
          % (rho, ', '.join('%.4f' % fl(x) for x in marg), fl(M)))
    print('      d_3..d_8 = %s' % ', '.join(str(x) for x in d[3:9]))
    print('      on (0, %s]:  D/s^3 >= %s - %.6f - %.2e = %.6f > 0 : %s'
          % (s0, quad_min, fl(rest), fl(tail), fl(LB), LB > 0))
    # sharper: subdivide [0, s0] and evaluate the Taylor polynomial of D/s^3 in arb
    hc = [arb(x) for x in d[3:N + 1]]
    nsub = 4096
    best = None
    for i in range(nsub):
        a, b = s0 * i / nsub, s0 * (i + 1) / nsub
        x = arb((a + b) / 2, (b - a) / 2)
        assert x.contains(arb(a)) and x.contains(arb(b))
        v = arb(0)
        for cf in reversed(hc):
            v = v * x + cf
        lo = lower_q(v) - tail
        best = lo if best is None or lo < best else best
    print('      sharper (arb Horner on %d subintervals): D/s^3 >= %.6f on (0, %s]' % (nsub, fl(best), s0))
    assert LB > 0 and best > 0
    return LB, best


def part_iii(s0=Q(1, 16), s1=Q(1, 4), maxdepth=40):
    stack = [(s0, s1, 0)]
    leaves, deepest = 0, 0
    min_ratio = None                                      # lower bound for D/s^3
    while stack:
        a, b, dep = stack.pop()
        x = arb((a + b) / 2, (b - a) / 2)
        assert x.contains(arb(a)) and x.contains(arb(b))
        v = D_ball(x)
        ok = v.is_finite() and lower_q(v) > 0
        if ok:
            leaves += 1
            deepest = max(deepest, dep)
            rr = lower_q(v) / b ** 3
            min_ratio = rr if min_ratio is None or rr < min_ratio else min_ratio
        else:
            assert dep < maxdepth, 'bisection depth exceeded at [%s, %s]' % (a, b)
            m = (a + b) / 2
            stack.append((a, m, dep + 1))
            stack.append((m, b, dep + 1))
    print('(iii) [%s, %s]: D > 0 on each of %d dyadic intervals (max depth %d); '
          'crude lower bound D/s^3 >= %.4f there' % (s0, s1, leaves, deepest, fl(min_ratio)))
    return leaves


def floats():
    import mpmath as mp
    mp.mp.dps = 30

    def h(s):
        s = mp.mpf(s)
        W = s + mp.mpf(9) / 2 * s * s
        q = 1 + s + mp.mpf(7) / 2 * s * s - 10 * s ** 3
        m = 1 / (2 * s) - 1
        mu = q * W / (1 + q * W) + m * 2 * W * (1 + q * W) / (1 + 2 * W + q * W * W)
        return (W * q ** (-mu) - (q - 1)) / s ** 3
    sm = mp.findroot(lambda t: mp.diff(h, t), mp.mpf('0.008'))
    print('      non-rigorous: min of D/s^3 on (0,1/4] is %s at s = %s; D(1/4)/(1/4)^3 = %s'
          % (mp.nstr(h(sm), 12), mp.nstr(sm, 10), mp.nstr(h(0.25), 10)))


if __name__ == '__main__':
    t0 = time.time()
    part_i()
    part_ii()
    part_iii()
    floats()
    print('C6 certified on (0, 1/4]  (%.1f s)' % (time.time() - t0))
