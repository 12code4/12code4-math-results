"""c5_real_axis.py -- EXTRA (not requested): claim C5 on the real axis, directly, and beyond s = 1/26.

Certifies, without the maximum modulus principle and independently of C4:
    f(s) <= 1 - 3s + (53/24)s^2 + B s^3   for all real 0 < s <= 1/4      (B = 15 by default),
i.e. the inequality of C5 on the whole range d >= 2 (also for non-integer d).

  (a) 0 < s <= 1/26:  g(s) = (f - T2)/s^3 = sum_k c_{k+3} s^k with exact c_k and the Cauchy
      tail of c4_circle.method_A (rho = 1/8); arb Horner evaluation on a subdivision of
      [0, 1/26] gives a certified upper bound for sup g (about 14.3014, attained at s = 1/26).
  (b) 1/26 <= s <= 1/4:  plain real ball evaluation of the literal formula (refcore.f_ball)
      with adaptive bisection; on each leaf [a,b]:  upper(f - T2) <= B a^3.
Run:  python3 c5_real_axis.py [B]        (~10 s; B rational, default 15)
"""
import sys
import time
from flint import arb, ctx
from refcore import Q, R0, T2, series_f, f_ball, T2_ball, upper_q, analyticity_margins, fl
from c4_circle import max_on_circle_crude

ctx.prec = 128


def part_a(N=70, rho=Q(1, 8), K0=512, nsub=4096):
    c = series_f(N + 1)
    assert tuple(c[:3]) == T2
    assert all(x < 1 for x in analyticity_margins(rho))
    M = max_on_circle_crude(f_ball, rho, K0)
    ratio = R0 / rho
    tail = M * R0 ** (-3) * ratio ** (N + 1) / (1 - ratio)      # valid for |s| <= 1/26
    gc = [arb(x) for x in c[3:]]
    sup = None
    for i in range(nsub):
        a, b = R0 * i / nsub, R0 * (i + 1) / nsub
        x = arb((a + b) / 2, (b - a) / 2)
        assert x.contains(arb(a)) and x.contains(arb(b))
        v = arb(0)
        for cf in reversed(gc):
            v = v * x + cf
        up = upper_q(v) + tail
        sup = up if sup is None or up > sup else sup
    print('(a) sup over 0 < s <= 1/26 of (f - T2)/s^3 <= %.6f   [series, tail <= %.1e]' % (fl(sup), fl(tail)))
    return sup


def part_b(B=Q(15), s0=R0, s1=Q(1, 4), maxdepth=40):
    # split [s0, s1] at dyadic points for clean bisection
    stack = [(s0, Q(5, 128), 0), (Q(5, 128), s1, 0)]
    leaves, deepest = 0, 0
    worst = Q(0)
    while stack:
        a, b, dep = stack.pop()
        x = arb((a + b) / 2, (b - a) / 2)
        assert x.contains(arb(a)) and x.contains(arb(b))
        v = f_ball(x) - T2_ball(x)
        ok = v.is_finite() and upper_q(v) <= B * a ** 3
        if ok:
            leaves += 1
            deepest = max(deepest, dep)
            worst = max(worst, upper_q(v) / a ** 3)
        else:
            assert dep < maxdepth, 'bisection depth exceeded at [%s, %s]' % (a, b)
            m = (a + b) / 2
            stack.append((a, m, dep + 1))
            stack.append((m, b, dep + 1))
    print('(b) on [1/26, 1/4]: f - T2 <= %s s^3 on each of %d intervals (max depth %d); '
          'largest leaf bound %.6f' % (B, leaves, deepest, fl(worst)))
    return leaves


def floats():
    import mpmath as mp
    mp.mp.dps = 30
    e = mp.e

    def g(s):
        s = mp.mpf(s)
        W = s + mp.mpf(9) / 2 * s * s
        q = 1 + s + mp.mpf(7) / 2 * s * s - 10 * s ** 3
        m = 1 / (2 * s) - 1
        G = lambda z: (1 + q * z) * (1 + 2 * z + q * z * z) ** m
        GW = G(W)
        R = {k: W ** k * mp.diff(G, W, k) / GW for k in (2, 3, 4)}
        L = mp.log(q)
        corr = 1 - L / 2 * R[2] + L * L / 8 * (R[4] + 4 * R[3] + 2 * R[2])
        f = s / e * GW * corr / (W * q)
        return (f - (1 - 3 * s + mp.mpf(53) / 24 * s * s)) / s ** 3
    sm = mp.findroot(lambda t: mp.diff(g, t), mp.mpf('0.055'))
    print('    non-rigorous (mpmath, numerical differentiation of G): sup over (0,1/4] of '
          '(f - T2)/s^3 = %s at s = %s (d = %s)' % (mp.nstr(g(sm), 10), mp.nstr(sm, 8), mp.nstr(1 / (2 * sm), 6)))


if __name__ == '__main__':
    B = Q(sys.argv[1]) if len(sys.argv) > 1 else Q(15)
    t0 = time.time()
    sup = part_a()
    assert sup <= B
    part_b(B)
    floats()
    print('CERTIFIED: f(s) <= 1 - 3s + (53/24)s^2 + %s s^3 for all real 0 < s <= 1/4  (%.1f s)' % (B, time.time() - t0))
