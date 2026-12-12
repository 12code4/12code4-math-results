"""c4_circle.py -- claim C4:  M3 := max_{|z|=1/26} |f(z) - 1 + 3z - (53/24) z^2| / (1/26)^3 <= 15.

Referee's own certification, blind to src/uniform.py.  Two structurally different methods.

Method A (Taylor series with certified tail; default):
  g(z) := (f(z) - T2(z))/z^3 = sum_{k>=0} c_{k+3} z^k,  r = 1/26.
  1. c_0..c_N exact rationals (refcore.series_f); c_0,c_1,c_2 = 1,-3,53/24 asserted.
  2. f is analytic on |s| <= rho (rho = 1/8; exact triangle-inequality margins, see
     refcore.analyticity_margins and the notes), so |c_k| <= M_rho rho^(-k) (Cauchy) with
     M_rho >= max_{|s|=rho} |f|, bounded by acb ball evaluation of f on arcs covering the
     upper half circle (f(conj s) = conj f(s)).
     tail := sup_{|z|=r} |sum_{k>N} c_k z^(k-3)| <= M_rho r^(-3) (r/rho)^(N+1)/(1 - r/rho).
  3. g_N(z) := sum_{k=3..N} c_k z^(k-3) is evaluated in ball arithmetic at the K+1 points
     z_j = r exp(i pi j/K), j = 0..K.  Every point of the upper half circle is within
     angle pi/(2K) of some z_j, and |d/dtheta g_N(r e^{i theta})| <= Lip := sum_{k>=4}
     (k-3)|c_k| r^(k-3) (exact).  Hence
         max_j |g_N(z_j)| - tail  <=  M3  <=  max_j |g_N(z_j)| + Lip*pi/(2K) + tail.
Method B (plain ball evaluation, adaptive bisection; flag --plain):
  the arc {r e^{i pi t}: t in [lo,hi]} (lo,hi dyadic) is enclosed in one acb ball, f is
  evaluated on it with the literal formula (refcore.f_ball), and |f - T2| * 26^3 <= bound
  is tested with exact comparison of the ball's upper bound; otherwise the arc is bisected.

Also prints a non-rigorous high-precision value of M3 (mpmath, Newton on the truncated series).

Run:  python3 c4_circle.py            (method A + float value, ~10 s)
      python3 c4_circle.py --plain    (method B as well, bound 15: ~10 s on 4 cores)
      python3 c4_circle.py --plain 149/10   (method B with the tighter bound 14.9: ~1 min)
"""
import sys
import time
from multiprocessing import Pool
from flint import arb, acb, ctx
from refcore import (Q, R0, T2, series_f, f_ball, T2_ball, upper_q, lower_q,
                     analyticity_margins, fl)

PREC = 128


def arc_ball(lo, hi, radius):
    """acb ball containing {radius * exp(i pi t): lo <= t <= hi}; lo, hi dyadic fmpq."""
    mid = (lo + hi) / 2
    rad = (hi - lo) / 2
    t = arb(mid, rad)
    assert t.contains(arb(lo)) and t.contains(arb(hi))
    return acb(t).exp_pi_i() * arb(radius)


def max_on_circle_crude(func, rho, K0):
    """Rational upper bound for max_{|s|=rho, Im s>=0} |func(s)| from K0 arcs."""
    best = Q(0)
    for j in range(K0):
        z = arc_ball(Q(j, K0), Q(j + 1, K0), rho)
        v = func(z)
        assert v.is_finite()
        best = max(best, upper_q(v.abs_upper()))
    return best


def method_A(N=70, rho=Q(1, 8), K0=512, K=2 ** 15, verbose=True):
    ctx.prec = PREC
    r = R0
    c = series_f(N + 1)                       # c_0..c_N
    assert tuple(c[:3]) == T2, 'f - T2 would not vanish to order 3'
    marg = analyticity_margins(rho)
    assert all(x < 1 for x in marg), marg
    M_rho = max_on_circle_crude(f_ball, rho, K0)
    # sanity: Cauchy inequalities must hold for the computed coefficients
    assert all(abs(c[k]) * rho ** k <= M_rho for k in range(N + 1))
    ratio = r / rho
    tail = M_rho * r ** (-3) * ratio ** (N + 1) / (1 - ratio)
    lip = sum((k - 3) * abs(c[k]) * r ** (k - 3) for k in range(4, N + 1))
    gc = [arb(c[k]) for k in range(3, N + 1)]
    rb = arb(r)
    best_up = Q(0)
    best_lo = Q(0)
    arg_best = None
    for j in range(K + 1):
        z = acb(arb(Q(j, K))).exp_pi_i() * rb
        v = acb(0)
        for a in reversed(gc):
            v = v * z + a
        up = upper_q(v.abs_upper())
        lo = lower_q(v.abs_lower())
        if up > best_up:
            best_up = up
            arg_best = j
        if lo > best_lo:
            best_lo = lo
    pi_up = upper_q(arb.pi())
    M3_up = best_up + lip * pi_up / (2 * K) + tail
    M3_lo = best_lo - tail
    if verbose:
        print('Method A: N = %d, rho = %s, margins on |s|<=rho (|q-1|,|qW|,|2W+qW^2|,|9s/2|) = %s'
              % (N, rho, ', '.join('%.4f' % fl(x) for x in marg)))
        print('  M_rho = max_{|s|=rho}|f| <= %.6f (from %d arcs)' % (fl(M_rho), K0))
        print('  tail <= %.3e,  Lip <= %.6f,  grid K = %d,  Lip*pi/(2K) <= %.3e'
              % (fl(tail), fl(lip), K, fl(lip * pi_up / (2 * K))))
        print('  grid max of |g_N| in [%.12f, %.12f] at theta = pi*%d/%d = %.6f'
              % (fl(best_lo), fl(best_up), arg_best, K, 3.141592653589793 * arg_best / K))
        print('  CERTIFIED:  %.9f <= M3 <= %.9f' % (fl(M3_lo), fl(M3_up)))
        print('  M3 <= 15 certified: %s' % (M3_up <= 15))
    return M3_lo, M3_up, c


def float_M3(c, dps=40):
    """Non-rigorous: maximise |g_N(r e^{i theta})| with mpmath."""
    import mpmath as mp
    mp.mp.dps = dps
    r = mp.mpf(1) / 26
    gc = [mp.mpf(int(x.p)) / int(x.q) for x in c[3:]]

    def g(th):
        z = r * mp.expj(th)
        return mp.polyval(gc[::-1], z)

    def h(th):                                  # |g|^2
        v = g(th)
        return v.real ** 2 + v.imag ** 2
    ths = [mp.pi * j / 4000 for j in range(4001)]
    j0 = max(range(4001), key=lambda j: h(ths[j]))
    th = mp.findroot(lambda t: mp.diff(h, t), ths[j0])
    return mp.sqrt(h(th)), th, mp.sqrt(h(0)), mp.sqrt(h(mp.pi))


# ---------------------------- Method B ----------------------------------------
def _plain_worker(args):
    lo, hi, bound_num, bound_den, maxdepth = args
    ctx.prec = PREC
    thr = Q(bound_num, bound_den) * R0 ** 3     # need |f - T2| <= bound * r^3
    stack = [(lo, hi, 0)]
    leaves = 0
    deepest = 0
    worst = Q(0)
    while stack:
        a, b, dep = stack.pop()
        z = arc_ball(a, b, R0)
        v = f_ball(z) - T2_ball(z)
        ok = False
        if v.is_finite():
            up = upper_q(v.abs_upper())
            ok = up <= thr
        if ok:
            leaves += 1
            deepest = max(deepest, dep)
            worst = max(worst, up)
        else:
            if dep >= maxdepth:
                return ('FAIL', str(a), str(b))
            mid = (a + b) / 2
            stack.append((a, mid, dep + 1))
            stack.append((mid, b, dep + 1))
    return ('OK', leaves, deepest, str(worst / R0 ** 3))


def method_B(bound=Q(15), logchunks=8, maxdepth=24, procs=4):
    chunks = 2 ** logchunks
    jobs = [(Q(j, chunks), Q(j + 1, chunks), int(bound.p), int(bound.q), maxdepth)
            for j in range(chunks)]
    t0 = time.time()
    with Pool(procs) as pool:
        res = pool.map(_plain_worker, jobs, chunksize=1)
    if any(x[0] != 'OK' for x in res):
        print('Method B: FAILED on', [x for x in res if x[0] != 'OK'][:3])
        return False
    leaves = sum(x[1] for x in res)
    deepest = max(x[2] for x in res)
    worst = max(Q(x[3]) for x in res)
    print('Method B: upper half circle split into %d arcs (finest pi/2^%d), every arc ball '
          'satisfies |f - T2|/r^3 <= %s; largest arc bound %.6f; %.1f s'
          % (leaves, deepest + logchunks, bound, fl(worst), time.time() - t0))
    print('  CERTIFIED (plain ball evaluation):  M3 <= %s' % bound)
    return True


if __name__ == '__main__':
    t0 = time.time()
    lo, up, c = method_A()
    print('  (method A time %.1f s)' % (time.time() - t0))
    M, th, g0, gpi = float_M3(c)
    import mpmath as mp
    print('Non-rigorous (mpmath, %d-term series): M3 = %s at arg z = +-%s;  |g(r)| = %s, |g(-r)| = %s'
          % (len(c) - 1, mp.nstr(M, 25), mp.nstr(th, 12), mp.nstr(g0, 12), mp.nstr(gpi, 12)))
    if '--plain' in sys.argv:
        i = sys.argv.index('--plain')
        bound = Q(sys.argv[i + 1]) if len(sys.argv) > i + 1 else Q(15)   # e.g. --plain 149/10
        method_B(bound)
