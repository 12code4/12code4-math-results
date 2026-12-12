"""Fresh referee: Remark check, f(s) <= 1-3s+53/24 s^2+15 s^3 on [1/26, 1/4] (the disc covers (0,1/26]).
Mean-value form on each subinterval, Arb."""
from flint import arb, acb, acb_series, ctx
from circle import g_of
ctx.prec = 128
N = 20000; a = arb(1)/26; b = arb(1)/4
worst = None; best = (0, None)
for k in range(N):
    lo = a + (b-a)*k/N; hi = a + (b-a)*(k+1)/N
    c = (lo+hi)/2; rho = (hi-lo)/2
    gc = g_of(acb(c), acb(1)).real
    ctx.cap = 2
    ser = g_of(acb_series([acb(arb(c.mid(), rho)), 1]), acb_series([1]))
    gp = abs(ser.coeffs()[1])
    # bound of g(s) - 15 s^3 on the interval: g(c)+|g'| rho - 15 lo^3
    up = gc + gp*rho - 15*lo**3
    if worst is None or up.upper() > worst.upper(): worst = arb(up.upper())
    v = float((gc/c**3).mid())
    if v > best[0]: best = (v, float(c.mid()))
print("max over [1/26,1/4] of upper bound for g(s)-15 s^3:", worst.mid().str(6, radius=False), "<= 0:", bool(worst <= 0))
print("float max of g(s)/s^3 on grid: %.4f at s=%.4f" % best)
