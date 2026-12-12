"""selftest.py -- consistency checks of the referee code (not a proof of anything by itself).

 1. series_f / series_D do not depend on the truncation order (cap).
 2. The ball formula f_ball (literal m = 1/(2s)-1) and the exact Taylor series agree to
    ~1e-30 at points of |z| = 1/26 and |z| = 1/10 (two independent encodings of f).
 3. Same for D_ball / series_D.
 4. Sample points on |z| = 1/26: |f - T2|/r^3 never exceeds the certified enclosure of M3.
Run:  python3 selftest.py     (~2 s)
"""
from flint import arb, acb, ctx
from refcore import Q, R0, series_f, series_D, f_ball, D_ball, T2_ball

ctx.prec = 200


def horner(co, z):
    v = acb(0)
    for a in reversed(co):
        v = v * z + arb(a)
    return v


if __name__ == '__main__':
    assert series_f(40) == series_f(90)[:40] and series_D(40) == series_D(90)[:40]
    N = 220
    cf, cd = series_f(N), series_D(N)
    worst_f = worst_d = 0.0
    for radius in (R0, Q(1, 10)):
        for j in range(0, 64):
            z = acb(arb(Q(j, 32))).exp_pi_i() * arb(radius)
            z = acb(z.real.mid(), z.imag.mid())            # an exact point near the circle
            df = (f_ball(z) - horner(cf, z)).abs_upper()
            dd = (D_ball(z) - horner(cd, z)).abs_upper()
            worst_f = max(worst_f, float(df))
            worst_d = max(worst_d, float(dd))
    # truncation at N = 220 on |z| = 1/10: (0.1*4.5)^220 ~ 1e-76
    print('max |f_ball - Taylor_219| over 128 points: %.2e' % worst_f)
    print('max |D_ball - Taylor_219| over 128 points: %.2e' % worst_d)
    assert worst_f < 1e-30 and worst_d < 1e-30
    mx = 0.0
    for j in range(0, 2000):
        z = acb(arb(Q(j, 1000))).exp_pi_i() * arb(R0)
        v = (f_ball(z) - T2_ball(z)) * 26 ** 3
        mx = max(mx, float(v.abs_upper()))
    print('max over 2000 sample points of |f - T2|/r^3 on |z| = 1/26 (direct formula): %.9f' % mx)
    assert mx < 14.8789672
    print('selftest OK')
